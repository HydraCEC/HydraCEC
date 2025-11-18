#ifndef HydraCEC_hpp_INCLUDED
#define HydraCEC_hpp_INCLUDED
#include <chrono>
#include <bits/stdc++.h>
#include <cstring>
#include <atomic>
#include <unordered_map>
#include <mutex>
#include <shared_mutex>

#include "utils/bitset.h"

extern "C" {
    #include "src/kissat.h"
}

struct kissat;
struct HydraCEC;
struct aiger;
enum gate_type {And, Xor, UNUSE};
enum solving_engine {NONE, SAT, EPS};
const std::string gate_type[6] = {"and", "xor", "majority", "HA", "FA", "UNUSE"};
const std::string engine_type[3] = {"NONE", "SAT", "EPS"};
class Bitset;

extern std::atomic<int> terminated;

struct type_gate {
    std::vector<int> in;
    int ins, out, type;
    type_gate() : ins(0), out(0), type(0) {}
    void push_in (int x) { in.push_back(x); ins = in.size(); }
    int       &operator [] (int index)       { return in[index]; }
    const int& operator [] (int index) const { return in[index]; }
    type_gate& operator = (const type_gate& other) = default;
};

struct type_cell {
    int fanouts = 0;
    int gate = 0;
    int is_carrier = 0;
};


struct verify_task {
    int u, v, engine;
    std::vector<std::pair<int, int>> struct_equal;
    std::atomic<int> solving; // 0: not start;    1: solving;     2: finish         3: can be propagate
    std::unordered_map<int, int> fanin_task;
    std::vector<int> PI;
    std::vector<int> forward_task, backward_task;
    std::vector<double> forward_weight, backward_weight;
    std::vector<int> fanin_cone;
    std::atomic<double> cost, benefit;
    int fanin_size;
    std::atomic<int> result;
    verify_task (int x, int y) {
        u = x, v = y;
        solving = 0;
        engine = NONE;
        struct_equal.clear();
        PI.clear();
        forward_task.clear();
        forward_weight.clear();
        backward_task.clear();
        backward_weight.clear();
        fanin_cone.clear();
        result = -1;
        cost = 0, benefit = 0;
    }
};

struct verified_pair {
private:
    std::vector<std::pair<int, int>> vp;
    mutable std::shared_mutex mtx;  
    std::atomic<size_t> sz{0};      
public:
    void push(std::pair<int, int> p) {
        std::unique_lock lock(mtx);
        vp.push_back(p);
        sz.store(vp.size(), std::memory_order_release);
    }

    int size() {
        return sz.load(std::memory_order_acquire);
    }
    
    std::pair<int, int> pop_back() {
        std::unique_lock lock(mtx);
        if (vp.empty()) return {-1, -1};
        auto p = vp.back();
        vp.pop_back();
        sz.store(vp.size(), std::memory_order_release);
        return p;
    }
    
    std::pair<int, int> operator[](size_t index) const {
        std::shared_lock lock(mtx);
        return vp[index];
    }

    bool empty() {
        return sz.load(std::memory_order_acquire) == 0;
    }

    void clear() {
        std::unique_lock lock(mtx);
        vp.clear();
        sz.store(0, std::memory_order_release);
    }
};

struct basesolver {
    int id;
    std::atomic<int> solving_state; // 1: SAT solving 0: not
    std::atomic<int> solving_engine; // SAT: 0, EPS: 1, not solving: -1
    std::atomic<int> need_terminated; // To stop EPCEC
    std::atomic<int> solving_task_id;
    kissat * ksolver;
    HydraCEC *controller;
    pthread_t thread_ptr;
    void terminate();
    verified_pair sharing_pairs;
    void SAT_solver_init();
    void import_pairs_from(std::pair<int, int> p);
    int imp_pair(cvec *c, int *lbd);
    basesolver (int idx, HydraCEC* s); 
};


struct HydraCEC {
    HydraCEC();
    int thread_num = 1;
    int ignore_size = 0;
    FILE* file;
    int maxvar, output, inputs, rounds = 18, stamp = 0;
    int *input, *topo_index, *used, *model, *size, *is_input, *topo_counter, *table, *fanout;
    std::vector<type_gate> gate;
    type_cell *cell;
    std::vector<int> *inv_C, *inv_V;
    std::vector<int> *epcec_in, *epcec_out;
    int maxR = 14;
    int select_dependency = 1;
    int eps_limit = 36;
    Bitset*** result;
    int *local_stamp;
    int **fanouts;
    int **counter;
    int **used_var;
    int **used_color;
    int **par;
    int **queue;
    int **xors_bot;
    int **bucket;
    std::vector<int> *node2task;
    std::chrono::high_resolution_clock::time_point clk_st = std::chrono::high_resolution_clock::now();
    std::vector<std::pair<int, std::pair<int, int>>> equal_pairs;
    std::vector<verify_task*> task;
    std::vector<basesolver*> worker;
    verified_pair verified_pairs;
    aiger *aig;
    int *use1, *use2, *q1, *q2;
    std::mutex select_task_mutex;
    BitsetPool global_pool;

    int  find_par(int id, int x);
    void cal_size();
    void cal_topo_index();
    void identify();
    void recalculate_outs();
    bool match_xor(int x);

    int  sign(int x);
    int  solve();
    void aiger_preprocess();
    bool logic_simulation();
    int  run_eps(bool exact, int thread_id, int task_id);
    bool simulate_eps_group(Bitset** result, int len_size, int thread_id, std::vector<int>* fanin_cone, bool use_global_pool = false);
    bool compare_structures(int x, int y);
    int  parallel_sweeping(int thread_num);
    double compute_beneficial(int thread_id, int u1, int v1, int u2, int v2);
    bool miter_verification(int id);
    void init_worker(int thread_num);
    void terminate_worker(int thread_num);
    void initialize_task_pool();
    void build_tbg();
    int  select_next_task(int thread_id, double &cost, double &benifit);
    void determine_task_engine();
    int  solve_task(int thread_id, int id);
    bool equivalence_propagate(int taskid, int thread_id);
};

void* seqsolve(void *arg);

#endif
