#include "HydraCEC.hpp"
#include "utils/aiger.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include "omp.h"

std::atomic<int> terminated;
int final_result = -1;
void HydraCEC::initialize_task_pool() {
    memset(use1, 0, sizeof(int) * (maxvar + 1));
    memset(use2, 0, sizeof(int) * (maxvar + 1));
    for (int i = 0; i < equal_pairs.size(); i++) {
        int u1 = equal_pairs[i].second.first;
        int v1 = equal_pairs[i].second.second;
        if (size[u1] + size[v1] < ignore_size) continue;

        int flag = 0;
        for (int j = 0; j < task.size(); j++) {
            int u2 = task[j]->u;
            int v2 = task[j]->v;
            if (size[u1] == size[u2] && size[v1] == size[v2]) {
                if (compare_structures(u1, u2) && compare_structures(v1, v2)) {
                    flag = 1;
                    task[j]->struct_equal.push_back(std::make_pair(u1, v1));
                    break;
                }
            }
            else if (size[v1] == size[u2] && size[u1] == size[v2]) {
                if (compare_structures(v1, u2) && compare_structures(u1, v2)) {
                    flag = 1;
                    task[j]->struct_equal.push_back(std::make_pair(u1, v1));
                    break;
                }
            }
        }
        if (!flag) {
            verify_task* newtask = new verify_task(u1, v1);
            task.push_back(newtask);
        }
    }
    verify_task* newtask = new verify_task(output>>1, output>>1);
    task.push_back(newtask);
    
}

double HydraCEC::compute_beneficial(int id, int u1, int v1, int u2, int v2) {
    memset(used_var[id], 0, sizeof(int) * (maxvar + 1));
    int l = 1, r = 0;
    queue[id][++r] = abs(u2), used_var[id][abs(u2)] = 1;
    if (v2 != u2)   queue[id][++r] = abs(v2), used_var[id][abs(v2)] = 1;
    while(l <= r) {
        int u = queue[id][l++];
        auto& gt = gate[cell[u].gate];
        if (gt.ins == 0) continue;
        if (gt.ins == 1) {
            int a = gt[0];
            a = abs(a);
            if (!used_var[id][a]) queue[id][++r] = a, used_var[id][a] = true;
            used_color[id][a] = std::max(used_color[id][u],used_color[id][a]);
            continue;
        }
        int a = gt[0], b = gt[1];
        a = abs(a), b = abs(b);
        if (!used_var[id][a]) queue[id][++r] = a, used_var[id][a] = 1;
        if (!used_var[id][b]) queue[id][++r] = b, used_var[id][b] = 1;
    }
    int size = r, partial = 0;
    l = 1, r = 0;
    queue[id][++r] = abs(u1), used_var[id][abs(u1)] += 2;
    if (v1 != u1)   queue[id][++r] = abs(v1), used_var[id][abs(v1)] += 2;
    while (l <= r) {
        int u = queue[id][l++];
        if (used_var[id][u] == 3) partial++;
        auto& gt = gate[cell[u].gate];
        if (gt.ins == 0) continue;
        int a = gt[0], b = gt[1];
        a = abs(a), b = abs(b);
        if (used_var[id][a] < 2) queue[id][++r] = a, used_var[id][a] += 2;
        if (used_var[id][b] < 2) queue[id][++r] = b, used_var[id][b] += 2;
    }
    if (used_var[id][u1] == 2 && used_var[id][v1] == 2) return 0;
    return 1.0 * partial * 50 / size;

}
void HydraCEC::build_tbg() {
    int tasks = task.size();
    #pragma omp parallel for schedule(guided, 128)
    for (int i = 0; i < tasks; i++) {
        int id = omp_get_thread_num();
        for (auto [task_id, counts] : task[i]->fanin_task) {
            if (task_id == i) continue;
            int fanin_size = task[task_id]->fanin_size;
            if (counts == 2) {
                double dep = 1.0 * fanin_size * 100 / task[i]->fanin_size;
                task[i]->forward_task.push_back(task_id);
                task[i]->forward_weight.push_back(dep);
            }
            else {
                assert(counts == 1);
                double dep = compute_beneficial(id, task[task_id]->u, task[task_id]->v, task[i]->u, task[i]->v);
                task[i]->forward_task.push_back(task_id);
                task[i]->forward_weight.push_back(dep);
            }
        }
    }

    for (int i = 0; i < tasks; i++) {
        for (int j = 0; j < task[i]->forward_task.size(); j++) {
            int preid = task[i]->forward_task[j];
            double wt = task[i]->forward_weight[j];
            task[preid]->backward_task.push_back(i);
            task[preid]->backward_weight.push_back(wt);
            task[i]->cost.store(task[i]->cost.load() + wt);
            task[preid]->benefit.store(task[preid]->benefit.load() + wt);
        }
    }
}

void HydraCEC::determine_task_engine() {
    for (int i = 0; i < task.size(); i++) {
        node2task[task[i]->u].push_back(i);
        node2task[task[i]->v].push_back(i);
    }
    int sats = 0, epss = 0;
    for (int i = 0; i < task.size(); i++) {
        int thread_id = 0;
        auto current = task[i];
        int u = current->u;
        int v = current->v;
        memset(used_var[thread_id], 0, sizeof(int) * (maxvar + 1));
        int l = 1, r = 0, connect = 0;
        queue[thread_id][++r] = abs(u), used_var[thread_id][abs(u)] = true;
        if (u != v) queue[thread_id][++r] = abs(v), used_var[thread_id][abs(v)] = true;
        int is = 0;
        while (l <= r) {
            int x = queue[thread_id][l++];
            if (is_input[x]) current->PI.push_back(x), ++is;
            for (int task_id : node2task[x]) current->fanin_task[task_id]++;
            auto& gt = gate[cell[x].gate];
            if (gt.ins == 0)  continue;
            int a = gt[0], b = gt[1];
            a = abs(a), b = abs(b);
            if (!used_var[thread_id][a]) queue[thread_id][++r] = a, used_var[thread_id][a] = true;
            if (!used_var[thread_id][b]) queue[thread_id][++r] = b, used_var[thread_id][b] = true;
        }
        current->fanin_size = r;
        current->fanin_cone.clear();
        for (int j = 1; j <= r; j++) {
            current->fanin_cone.push_back(queue[thread_id][j]);
        }
        for (int j = 1; j <= r; j++) {
            par[thread_id][queue[thread_id][j]] = queue[thread_id][j];
            xors_bot[thread_id][queue[thread_id][j]] = 0;
        }
        for (int j = 1; j <= r; j++) {
            int node = queue[thread_id][j];
            int c = cell[node].gate;
            if (is_input[node]) continue;
            if (gate[c].type == Xor) {
                int a = abs(gate[c][0]), b = abs(gate[c][1]);
                int c1 = cell[a].gate, c2 = cell[b].gate;
                if (!c1 || !c2 || gate[c1].type != Xor || gate[c2].type != Xor) continue;
                par[thread_id][find_par(thread_id, a)] = find_par(thread_id, node);
                par[thread_id][find_par(thread_id, b)] = find_par(thread_id, node);
            }
            else if (gate[c].type == And && is_input[abs(gate[c][0])] && is_input[abs(gate[c][1])]) {
                connect++;
            }
        }
        for (int j = 1; j <= r; j++) {
            int node = queue[thread_id][j];
            if (find_par(thread_id, node) == node) continue;
            xors_bot[thread_id][par[thread_id][node]]++;
        }
        int mx = 0;
        for (int j = 1; j <= r; j++) {
            int node = queue[thread_id][j];
            if (xors_bot[thread_id][node] <= 2) continue;
            bucket[thread_id][++xors_bot[thread_id][node]]++;
            mx = std::max(mx, xors_bot[thread_id][node]);
        }
        double score = mx;
        double con = (is > 1) ? (2.0 * connect / (is * (is - 1))) : 0;
        for (int j = 3; j < mx; j++) {
            bucket[thread_id][j + 1] += bucket[thread_id][j] >> 2;
            bucket[thread_id][j] %= 2;
        }
        while (mx > 0 && bucket[thread_id][mx] >= 4) {
            score++;
            bucket[thread_id][mx] /= 4;
        }
        for (int j = 1; j <= mx; j++) bucket[thread_id][j] = 0;
        score /= (is ? 1.0 * is : 1.0);
        if (is <= eps_limit && score >= 0.2 && con >= 0.25) current->engine = EPS;
        else current->engine = SAT;
        if (current->engine == SAT) sats++;
        else epss++;
    }
}
int  HydraCEC::select_next_task(int id, double &cost, double &benifit) { 
    std::lock_guard<std::mutex> lock(select_task_mutex); 
    cost = 0, benifit = 0;
    if (!select_dependency) {
        for (int i = 0; i < task.size(); i++) {
            if (task[i]->solving == 0) {
                task[i]->solving = 1; 
                return i;
            }
        }
        return -1;
    }
    double min_cost = 1e9, max_benifit = -1;
    int select_task = -1;
    for (int i = 0; i < task.size() - 1; i++) {
        if (task[i]->solving == 0) {
            double cost = task[i]->cost.load(), benifit = task[i]->benefit.load();
            if (cost < min_cost || (cost == min_cost && benifit > max_benifit)) {
                min_cost = cost;
                max_benifit = benifit;
                select_task = i;
            }
        }
    }
    if (select_task == -1) {
        int last_task = task.size() - 1;
        if (task[last_task]->solving == 0) {
            select_task = last_task;
            min_cost = task[last_task]->cost.load();
            max_benifit = task[last_task]->benefit.load();
        }
    }
    cost = min_cost;
    benifit = max_benifit;
    if (select_task != -1)
        task[select_task]->solving = 1;
    return select_task;
}

void HydraCEC::init_worker(int thread_num) {
    terminated = 0;
    for (int i = 0; i < thread_num; i++) {
        basesolver* w = new basesolver(i, this);
        worker.push_back(w);
    }
}

void HydraCEC::terminate_worker(int thread_num) {
    for (int i = 0; i < thread_num; i++) 
        worker[i]->terminate();
}

int HydraCEC::parallel_sweeping(int thread_num) { // 1: equivalent, 0: nonequivalent, -1: unknown
    global_pool.init(1 << maxR, maxvar / 10);
    init_worker(thread_num);
    initialize_task_pool();
    determine_task_engine();
    build_tbg();
    for (int i = 0; i < thread_num; i++) {
        local_stamp[i] = 0;
        memset(used_var[i], 0, sizeof(int) * (maxvar + 1));
    }
    for (int i = 0; i < thread_num; i++) {
        pthread_create(&(worker[i]->thread_ptr), NULL, seqsolve, worker[i]);
    }
    for (int i = 0; i < thread_num; i++) {
        pthread_join(worker[i]->thread_ptr, NULL);
    }
    return final_result;
}
