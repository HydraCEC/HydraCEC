#include "HydraCEC.hpp"

extern "C" {
   #include "src/internal.h"
}

extern std::atomic<int> terminated;
extern int final_result;

bool HydraCEC::compare_structures(int x, int y) {
    if (size[x] != size[y]) return false;
    q1[0] = abs(x), use1[abs(x)] = true;
    q2[0] = abs(y), use2[abs(y)] = true;
    int l1 = 0, r1 = 0, l2 = 0, r2 = 0, flag = true;
    while(l1 <= r1 && l2 <= r2) {
        int u = q1[l1++];
        int v = q2[l2++];
        auto& gt1 = gate[cell[u].gate];
        auto& gt2 = gate[cell[v].gate];
        if (gt1.ins != gt2.ins || gt1.type != gt2.type) {flag = false; break;}
        if (gt1.ins == 0) continue;
        int a = gt1[0], b = gt1[1];
        int c = gt2[0], d = gt2[1];
        int va = abs(a), vb = abs(b), vc = abs(c), vd = abs(d);
        if (size[va] != size[vc]) std::swap(c, d), std::swap(vc, vd);
        if (size[va] != size[vc] || size[vb] != size[vd]) {flag = false; break;}
        if (size[va] == size[vb]) {
            if (sign(a) != sign(c)) std::swap(c, d), std::swap(vc, vd);
            if (use1[va] != use2[vc]) std::swap(c, d), std::swap(vc, vd);
        }
        if (sign(a) != sign(c) || sign(b) != sign(d)) {flag = false; break;}
        if (use1[va] != use2[vc] || use1[vb] != use2[vd]) {flag = false; break;}
        if (!use1[va]) q1[++r1] = va, q2[++r2] = vc, use1[va] = use2[vc] = true;
        if (!use1[vb]) q1[++r1] = vb, q2[++r2] = vd, use1[vb] = use2[vd] = true;
    }
    for (int i = 0; i <= r1; i++) use1[q1[i]] = 0;
    for (int i = 0; i <= r2; i++) use2[q2[i]] = 0;
    return flag;
}

int HydraCEC::solve_task(int thread_id, int id) { //equivalent 1, nonequivalent 0, unknown -1
    int x = task[id]->u, y = task[id]->v;
    if (task[id]->engine == EPS) {
        epcec_in[thread_id].clear();
        for (int i = 0; i < task[id]->PI.size(); i++)
            epcec_in[thread_id].push_back(task[id]->PI[i]);
        epcec_out[thread_id].clear();
        epcec_out[thread_id].push_back(x); 
        epcec_out[thread_id].push_back(y);
        worker[thread_id]->solving_engine = 1;
        return run_eps(1, thread_id, id);
    }

    worker[thread_id]->SAT_solver_init();
    kissat* ksolver = worker[thread_id]->ksolver;
    int stamp = ++local_stamp[thread_id];
    int l = 1, r = 0;
    queue[thread_id][++r] = abs(x), used_var[thread_id][abs(x)] = stamp;
    if (x != y) queue[thread_id][++r] = abs(y), used_var[thread_id][abs(y)] = stamp;
    while(l <= r) {
        int u = queue[thread_id][l++];
        auto& gt = gate[cell[u].gate];
        if (gt.ins == 0) continue;
        if (gt.ins == 1 && x != y) {
            int a = gt[0];
            kissat_add(ksolver, u), kissat_add(ksolver, -a); kissat_add(ksolver, 0);
            kissat_add(ksolver, -u), kissat_add(ksolver, a); kissat_add(ksolver, 0);
            a = abs(a);
            if (used_var[thread_id][a] != stamp) queue[thread_id][++r] = a, used_var[thread_id][a] = stamp;
            continue;
        }
        int a = gt[0], b = gt[1];
        if (gt.type == And) {
            kissat_add(ksolver, -u); kissat_add(ksolver, a); kissat_add(ksolver, 0);
            kissat_add(ksolver, -u); kissat_add(ksolver, b); kissat_add(ksolver, 0);
            kissat_add(ksolver, -a); kissat_add(ksolver, -b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
        } 
        else {
            assert(gt.type == Xor);
            kissat_add(ksolver, -a); kissat_add(ksolver, -b); kissat_add(ksolver, -u); kissat_add(ksolver, 0);
            kissat_add(ksolver, -a); kissat_add(ksolver, b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
            kissat_add(ksolver, a); kissat_add(ksolver, -b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
            kissat_add(ksolver, a); kissat_add(ksolver, b); kissat_add(ksolver, -u); kissat_add(ksolver, 0);
        }
        a = abs(a), b = abs(b);
        if (used_var[thread_id][a] != stamp) queue[thread_id][++r] = a, used_var[thread_id][a] = stamp;
        if (used_var[thread_id][b] != stamp) queue[thread_id][++r] = b, used_var[thread_id][b] = stamp;
    }
    
    worker[thread_id]->sharing_pairs.clear();
    for (int i = 0; i < verified_pairs.size(); i++) {
        int x = verified_pairs[i].first, y = verified_pairs[i].second;
        if (used_var[thread_id][abs(x)] == stamp || used_var[thread_id][abs(y)] == stamp) {
            kissat_add(ksolver, -x); kissat_add(ksolver, y); kissat_add(ksolver, 0);
            kissat_add(ksolver, x); kissat_add(ksolver, -y); kissat_add(ksolver, 0);
        }
    }

    if (x != y) {
        kissat_add(ksolver, -x), kissat_add(ksolver, -y), kissat_add(ksolver, 0);
        kissat_add(ksolver, x), kissat_add(ksolver, y), kissat_add(ksolver, 0);
        worker[thread_id]->solving_engine = 0;
        if (terminated == 2)  return -1;
        worker[thread_id]->solving_state = 1;
        int result = kissat_solve(ksolver);  
        worker[thread_id]->solving_state = 0;
        
        kissat_release(ksolver);
        if (result == 20) return 1;
        else if (result == 10) return 0;
        else return -1;
    }
    else {
        int o = output >> 1;
        if (output & 1) {
            kissat_add(ksolver, -o); kissat_add(ksolver, 0);
        } 
        else {
            kissat_add(ksolver, o); kissat_add(ksolver, 0);
        }
        worker[thread_id]->solving_engine = 0;
        if (terminated == 2)  return -1;
        worker[thread_id]->solving_state = 1;
        int result = kissat_solve(ksolver);
        worker[thread_id]->solving_state = 0;
        kissat_release(ksolver);
        if (result == 20) return 1;
        else if (result == 10) return 0;
        else return -1;
    }
}

bool HydraCEC::miter_verification(int id) {
    worker[id]->SAT_solver_init();
    kissat* ksolver = worker[id]->ksolver;
    worker[id]->solving_engine = 0;
    int stamp = ++local_stamp[id];
    std::queue<int> q;
    int o = output >> 1;
    q.push(o), used_var[id][o] = stamp;
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        auto& gt = gate[cell[u].gate];
        if (gt.ins == 0) continue;
        assert(gt.ins == 2);
        int a = gt[0], b = gt[1];
        if (gt.type == And) {
            kissat_add(ksolver, -u); kissat_add(ksolver, a); kissat_add(ksolver, 0);
            kissat_add(ksolver, -u); kissat_add(ksolver, b); kissat_add(ksolver, 0);
            kissat_add(ksolver, -a); kissat_add(ksolver, -b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
        } 
        else {
            assert(gt.type == Xor);
            kissat_add(ksolver, -a); kissat_add(ksolver, -b); kissat_add(ksolver, -u); kissat_add(ksolver, 0);
            kissat_add(ksolver, -a); kissat_add(ksolver, b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
            kissat_add(ksolver, a); kissat_add(ksolver, -b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
            kissat_add(ksolver, a); kissat_add(ksolver, b); kissat_add(ksolver, -u); kissat_add(ksolver, 0);
        }
        a = abs(a), b = abs(b);
        if (used_var[id][a] != stamp) q.push(a), used_var[id][a] = stamp;
        if (used_var[id][b] != stamp) q.push(b), used_var[id][b] = stamp;
    }    
    for (int i = 0; i < verified_pairs.size(); i++) {
        int x = verified_pairs[i].first, y = verified_pairs[i].second;
        kissat_add(ksolver, -x); kissat_add(ksolver, y); kissat_add(ksolver, 0);
        kissat_add(ksolver, x); kissat_add(ksolver, -y); kissat_add(ksolver, 0);
    }
    if (output & 1) {
        kissat_add(ksolver, -o); kissat_add(ksolver, 0);
    } 
    else {
        kissat_add(ksolver, o); kissat_add(ksolver, 0);
    }
    int result = kissat_solve(ksolver);  

    if (result == 10) {
        int input_vector[inputs];
        for (int i = 0; i < inputs; i++) {
            int kval = kissat_value(ksolver, input[i]);
            if (kval > 0) 
                input_vector[i] = 1;
            else if (kval < 0) 
                input_vector[i] = 0;
            else 
                input_vector[i] = rand() % 2;
        }
    }
    return result == 20;
}

void* seqsolve(void *arg) {
    basesolver* t = static_cast<basesolver*>(arg);
    HydraCEC* S = t->controller;
    int id = t->id;
    double cost = 0, benifit = 0;
    while (!terminated) {
        int taskid = S->select_next_task(id, cost, benifit);
        if (taskid == -1) return NULL;
        assert(taskid >= 0 && taskid < S->task.size());
        S->worker[id]->solving_task_id = taskid;
        int eq = S->solve_task(id, taskid);
        S->task[taskid]->solving = 2;
        S->task[taskid]->result = eq;
        if (terminated == 2) return NULL;
        if (taskid == S->task.size() - 1) {
            assert(eq != -1);
            final_result = eq;
            terminated = 2; 
            S->terminate_worker(S->thread_num);
            return NULL;
        }
        for (int i = 0; i < S->task[taskid]->forward_task.size(); i++) {
            int preid = S->task[taskid]->forward_task[i];
            assert(preid >= 0 && preid < S->task.size());
            S->task[preid]->benefit.store(S->task[preid]->benefit.load() - S->task[taskid]->forward_weight[i]);
        }
        for (int i = 0; i < S->task[taskid]->backward_task.size(); i++) {
            int sufid = S->task[taskid]->backward_task[i];
            assert(sufid >= 0 && sufid < S->task.size());
            S->task[sufid]->cost.store(S->task[sufid]->cost.load() - S->task[taskid]->backward_weight[i]);
        }
        if (eq == 1) {
            if (S->equivalence_propagate(taskid, id)) {
                final_result = eq;
                terminated = 2; 
                S->terminate_worker(S->thread_num);
                return NULL;
            }
        }
        S->worker[id]->solving_engine = -1;
    }
    return NULL;
}
