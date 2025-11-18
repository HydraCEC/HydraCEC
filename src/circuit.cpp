#include "HydraCEC.hpp"
#include "omp.h"

int HydraCEC::sign(int x) {
    return x ? (x > 0 ? 1 : -1) : 0;
}

void HydraCEC::cal_size() {
    size = new int[maxvar + 1];
    for (int i = 1; i <= maxvar; i++) size[i] = 0;
    #pragma omp parallel for schedule(static, 1)
    for (int i = 0; i < thread_num; i++) {
        for (int j = 1; j <= maxvar; j++) used_var[i][j] = 0;
    }
    #pragma omp parallel for schedule(guided, 128)
    for (int i = 1; i <= maxvar; i++) {
        int id = omp_get_thread_num();
        int l = 1, r = 0;
        queue[id][++r] = i, used_var[id][i] = i;
        while (l <= r) {
            int u = queue[id][l++];
            auto& gt = gate[cell[u].gate];
            if (gt.ins == 0) continue;
            assert(gt.ins == 2);
            int a = gt[0], b = gt[1];
            a = abs(a), b = abs(b);
            if (used_var[id][a] != i) queue[id][++r] = a, used_var[id][a] = i;
            if (used_var[id][b] != i) queue[id][++r] = b, used_var[id][b] = i;
        }   
        size[i] = r;
    }
}

void HydraCEC::cal_topo_index() {
    for (int i = 1; i <= maxvar; i++) topo_counter[i] = 0;
    int cnt = 0;
    std::queue<int> q;
    for (int i = 0; i < inputs; i++) {
        q.push(input[i]);
        topo_index[input[i]] = ++cnt;
    }
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        for (int i = 0; i < inv_V[u].size(); i++) {
            int v = inv_V[u][i];
            topo_counter[v]++;
            if (topo_counter[v] == 2) {
                q.push(v);
                topo_index[v] = ++cnt;
            }
        }
    }
    
}

bool HydraCEC::match_xor(int x) { // check clause x, -y, -z <==> xor
    int y = gate[x][0], z = gate[x][1];
    if (y >= 0 || z >= 0) return false;
    int gy = cell[-y].gate, gz = cell[-z].gate;
    if (!gy || !gz || gate[gy].type || gate[gy].type) return false;
    int u1 = gate[gy][0], v1 = gate[gy][1];
    int u2 = gate[gz][0], v2 = gate[gz][1];
    if (u1 == -u2 && v1 == -v2) goto doit;
    if (u1 == -v2 && v1 == -u2) goto doit;
    return false;
doit:
    if (cell[-y].fanouts <= 1) cell[-y].gate = 0, gate[gy].type = UNUSE;
    if (cell[-z].fanouts <= 1) cell[-z].gate = 0, gate[gz].type = UNUSE;
    gate[x][0] = gate[gy][0], gate[x][1] = gate[gy][1];
    gate[x].type = Xor;
    return true;
}

void HydraCEC::recalculate_outs() {
    for (int i = 1; i <= maxvar; i++) cell[i].fanouts = 0;
    for (int i = 1; i < gate.size(); i++) {
        if (gate[i].type == UNUSE) continue;
        for (int j = 0; j < gate[i].ins; j++) {
            cell[abs(gate[i][j])].fanouts++;
        }
    }
}

int HydraCEC::find_par(int id, int x) {
    return x == par[id][x] ? x : (par[id][x] = find_par(id, par[id][x]));
}

void HydraCEC::identify() {
    recalculate_outs();
    for (int i = 1; i <= maxvar; i++) {
        int c = cell[i].gate;
        if (!c || gate[c].type) continue;
        if (match_xor(c)) continue;
    }
    recalculate_outs();

    inv_C = new std::vector<int>[maxvar + 1];
    for (int i = 1; i < gate.size(); i++) {
        if (gate[i].type == UNUSE) continue;
        for (int j = 0; j < gate[i].ins; j++) {
            inv_C[abs(gate[i][j])].push_back(i);
        }
    }
    inv_V = new std::vector<int>[maxvar + 1];  
    for (int i = 1; i <= maxvar; i++) {
        int c = cell[i].gate;
        if (gate[c].type == UNUSE) continue;
        for (int j = 0; j < gate[c].ins; j++) {
            inv_V[abs(gate[c][j])].push_back(i);
        }
    }
    for (int i = 1; i <= maxvar; i++) fanout[i] = inv_C[i].size();
}
