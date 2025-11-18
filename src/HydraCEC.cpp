#include "HydraCEC.hpp"
#include "utils/bitset.h"
#include "omp.h"
  
extern "C" {
    #include "utils/aiger.h"
}
HydraCEC::HydraCEC() {

}
void HydraCEC::aiger_preprocess() {
    aiger_read_from_file(aig, file);
    maxvar = aig->maxvar;
    output = aig->outputs[0].lit;
    inputs = aig->num_inputs;
    use1 = new int[maxvar + 1];
    use2 = new int[maxvar + 1];
    q1 = new int[maxvar + 1];
    q2 = new int[maxvar + 1];
    node2task = new std::vector<int>[maxvar + 1];
    is_input = new int[maxvar + 1];
    used = new int[maxvar + 1];
    model = new int[maxvar + 1];
    topo_counter = new int[maxvar + 1];
    fanout = new int[maxvar + 1];
    table = new int[maxvar + 1];
    cell = new type_cell[maxvar + 1];
    topo_index = new int[maxvar + 1];
    result = new Bitset**[thread_num]; 
    fanouts = new int*[thread_num];
    used_var = new int*[thread_num];
    used_color = new int*[thread_num];
    counter = new int*[thread_num];
    queue = new int*[thread_num];
    par = new int*[thread_num];
    xors_bot = new int*[thread_num];
    bucket = new int*[thread_num];
    epcec_in = new std::vector<int>[thread_num];
    epcec_out = new std::vector<int>[thread_num];
    local_stamp = new int[thread_num];
    for (int i = 0; i < thread_num; i++) {
        result[i] = new Bitset*[maxvar + 1];
        queue[i] = new int[maxvar + 1]; 
        counter[i] = new int[maxvar + 1]; 
        fanouts[i] = new int[maxvar + 1];
        used_var[i] = new int[maxvar + 1];
        used_color[i] = new int[maxvar + 1];
        par[i] = new int[maxvar + 1];
        xors_bot[i] = new int[maxvar + 1];
        bucket[i] = new int[maxvar + 1];
        local_stamp[i] = 0;
        for (int j = 1; j <= maxvar; j++) {
            result[i][j] = nullptr;
            bucket[i][j] = 0;
        }
    }
    gate.emplace_back();
    for (int i = 0; i < aig->num_ands; i++) {
        auto g = aig->ands[i];
        int o  = aiger_lit2var(g.lhs);
        int i0 = aiger_lit2var(g.rhs0);
        int i1 = aiger_lit2var(g.rhs1);
        gate.emplace_back();
        int id = gate.size() - 1;
        gate[id].push_in(i0 * (g.rhs0 & 1 ? -1 : 1));
        gate[id].push_in(i1 * (g.rhs1 & 1 ? -1 : 1));
        gate[id].out = o;
        cell[o] = (type_cell) {0, id, 0};
    }
    input = new int[inputs];
    for (int i = 0; i < inputs; i++) input[i] = aig->inputs[i].lit >> 1; 
    for (int i = 1; i <= maxvar; i++) used[i] = is_input[i] = 0;
    for (int i = 1; i < gate.size(); i++) {
        used[abs(gate[i][0])] = 1;
        used[abs(gate[i][1])] = 1;
    }
    int k = 0;
    for (int i = 0; i < inputs; i++)
        if (used[input[i]])
            input[k++] = input[i];
    inputs =  k;
    for (int i = 0; i < inputs; i++) is_input[input[i]] = 1; 
    
    if (maxvar > 100000) {
        eps_limit = 30;
        ignore_size = 100;
        if (maxvar > 1000000) ignore_size = 200;        
    }
}


HydraCEC* HydraCEC_init(int argv, char* args[]) {
    if (argv < 3 || argv > 4) {
        printf("Usage: ./HydraCEC <input_file> <thread_num> [version (0: basic, 1: advanced)]\n");
        exit(-1);
    }
    HydraCEC *S = new HydraCEC();
    S->aig = aiger_init();
    S->file = fopen(args[1], "r");
    S->thread_num = atoi(args[2]);
    if (argv == 4)
        S->select_dependency = atoi(args[3]);
    return S;
}

int HydraCEC::solve() { // 1: equivalent, 0: nonequivalent, -1: unknown
    omp_set_num_threads(thread_num);
    aiger_preprocess();
    identify();
    cal_topo_index();
    cal_size();
    if (inputs <= 5) {
        init_worker(1);
        return miter_verification(0);
    } else {
        if (!logic_simulation()) return 0;
        return parallel_sweeping(thread_num);
    }
}

int main(int argv, char* args[]) {
    HydraCEC *S = HydraCEC_init(argv, args);
    int res = S->solve();
    if (res == 1) printf("Networks are equivalent\n");
    else if (res == 0) printf("Networks are not equivalent\n");
    else printf("UNKNOWN\n");
    return 0;
}
