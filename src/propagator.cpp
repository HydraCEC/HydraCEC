#include "HydraCEC.hpp"

bool HydraCEC::equivalence_propagate(int taskid, int thread_id) {
    bool is_last_task = (taskid == task.size() - 1);
    int u = task[taskid]->u;
    int v = task[taskid]->v;
    if (abs(u) <= maxvar && abs(v) <= maxvar && abs(u) != 0 && abs(v) != 0) {
        std::pair<int, int> p = std::make_pair(u, v);
        verified_pairs.push(p);
        for (int j = 0; j < task[taskid]->struct_equal.size(); j++) {
            int u1 = task[taskid]->struct_equal[j].first;
            int v1 = task[taskid]->struct_equal[j].second;
            if (abs(u1) > maxvar || abs(v1) > maxvar || abs(u1) == 0 || abs(v1) == 0) continue;
            verified_pairs.push(task[taskid]->struct_equal[j]);
        }
        for (int i = 0; i < thread_num; i++) {
            if (i == thread_id) continue;
            worker[i]->import_pairs_from(p);
            for (int j = 0; j < task[taskid]->struct_equal.size(); j++) 
                worker[i]->import_pairs_from(task[taskid]->struct_equal[j]);
        }
    }
    return is_last_task;
}

