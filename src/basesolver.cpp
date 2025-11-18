#include "HydraCEC.hpp"

basesolver::basesolver(int idx, HydraCEC* S) {
    id = idx;
    controller = S;
    solving_state = 0;
    solving_engine = -1;
    need_terminated = 0;
    solving_task_id = -1;
}

int basesolver::imp_pair(cvec *c, int *lbd) {
    if (sharing_pairs.empty()) return -1;
    std::pair<int, int> p = sharing_pairs.pop_back();
    cvec_push(c, p.first);
    cvec_push(c, p.second);
    *lbd = 2;
    return 1;
}

int call_back_in(void *s, cvec *c, int *lbd) {
    basesolver* S = (basesolver *) s;
    return S->imp_pair(c, lbd); 
} 

void basesolver::SAT_solver_init() {
    ksolver = kissat_init();
    kissat_set_prs_import_clause_function(ksolver, call_back_in, this);
}

void basesolver::terminate() {
    need_terminated = 1;
    if (solving_engine == 0 && solving_state == 1) {
        kissat_terminate(ksolver);
    }
}

void basesolver::import_pairs_from(std::pair<int, int> p) {
    if (solving_engine == 0) {
        p.second = -p.second;
        sharing_pairs.push(p);
        p.first = -p.first, p.second = -p.second;
        sharing_pairs.push(p);
    }
}



