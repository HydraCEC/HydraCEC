#include "HydraCEC.hpp"
#include "utils/aiger.h"
#include "utils/bitset.h"

bool HydraCEC::simulate_eps_group(Bitset** result, int len_size, int id, std::vector<int>* fanin_cone, bool use_global_pool) {
    int stamp = ++local_stamp[id];
    int cone_size = fanin_cone->size();
    for (int i = 0; i < cone_size; i++) {
        int u = (*fanin_cone)[i];
        used_var[id][u] = stamp;
        fanouts[id][u] = inv_C[u].size();
        counter[id][cell[u].gate] = 0;
    }
    int l = 1, r = 0;
    for (int i = 0; i < epcec_in[id].size(); i++) {
        assert(result[epcec_in[id][i]] != nullptr);
        queue[id][++r] = epcec_in[id][i];
    }
    while (l <= r) {
        int u = queue[id][l++];
        for (int i = 0; i < inv_C[u].size(); i++) {
            int c = inv_C[u][i];
            int v = abs(gate[c].out);
            if (used_var[id][v] != stamp) continue;
            if (++counter[id][c] != gate[c].ins) continue;
            queue[id][++r] = v;
            if (len_size < (1 << maxR)) {
                assert(use_global_pool == false);
                result[v] = new Bitset();
                result[v] -> allocate(len_size);
            }
            else {
                assert(use_global_pool == true);
                if (result[v] == nullptr) result[v] = global_pool.allocate();
            }
            int l1 = gate[c][0], l2 = gate[c][1];
            int v1 = abs(l1), v2 = abs(l2);
            assert(result[v1] != nullptr && result[v2] != nullptr);
            if (gate[c].type == And)
                result[v]->ands(*result[v1], *result[v2], gate[c].out, l1, l2);
            else if (gate[c].type == Xor)
                result[v]->xors(*result[v1], *result[v2], gate[c].out, l1, l2);
        }
    }
    assert(r == cone_size);
    int o = output >> 1;
    bool res = true;
    if (epcec_out[id].size() == 2) {
        Bitset* bitx = result[epcec_out[id][0]];
        Bitset* bity = result[epcec_out[id][1]];
        for (int i = 0; i < bitx -> m_size; i++)
            if (bitx->array[i] != bity->array[i]) {res = false; break;}
    } 
    else {
        Bitset& bit = *result[o];
        if (output & 1) bit.flip();
        for (int i = 0; i < bit.m_size; i++)
            if (bit.array[i] != 0) res = false;
        if (!res) {
            for (int i = 0; i < bit.m_size * 64; i++) {
                if (bit[i] == 0) continue;
                int input_vector[inputs];
                for (int j = 0; j < inputs; j++) {
                    input_vector[j] = (*result[input[j]])[i];
                }
            }
        }
    }
    return res;
}

int HydraCEC::run_eps(bool exact, int thread_id, int task_id) {
    assert(task[task_id]->fanin_cone.size() > 0);
    int num_inputs = epcec_in[thread_id].size();
    assert(num_inputs == task[task_id]->PI.size());
    if (num_inputs <= 6) {
        Bitset** result = new Bitset*[maxvar + 1];
        for (int i = 0; i < num_inputs; i++) {
            result[epcec_in[thread_id][i]] = new Bitset();
            result[epcec_in[thread_id][i]] -> allocate(1LL << 6);
        }
        for (int i = 0; i < num_inputs; i++) {
            ull s = 0;
            for (int j = 0; j < (1LL << num_inputs); j++) {
                s <<= 1;
                if (j & (1 << (num_inputs - i - 1))) {
                    s |= 1;
                }
            }
            result[epcec_in[thread_id][i]]->array[0] = s;
        }
        return simulate_eps_group(result, 1 << 6, thread_id, &task[task_id]->fanin_cone, false);
    }
    else if (num_inputs < maxR) {
        Bitset** result = new Bitset*[maxvar + 1];
        for (int i = 0; i < num_inputs; i++) {
            result[epcec_in[thread_id][i]] = new Bitset();
            result[epcec_in[thread_id][i]] -> allocate(1LL << num_inputs);
        }
        int sz = 1 << epcec_in[thread_id].size();
        int unit = sz;
        for (int i = 0; i < epcec_in[thread_id].size(); i++) {
            int input_var = epcec_in[thread_id][i];
            unit >>= 1;
            if (unit >= 64) {
                const ull all_zero = 0;
                const ull all_one = ~all_zero;
                for (int j = 0; j < sz/64; j++) {
                    int value = (j * 64 / unit) % 2;
                    if (value) result[input_var]->array[j] = all_one;
                    else result[input_var]->array[j] = all_zero;
                }
            } 
            else {
                for (int j = 0; j < 64; j++) {
                    int value = (j >> (num_inputs - i - 1)) & 1;
                    if (value) result[input_var]->reset(j);
                    else result[input_var]->set(j);
                }
                
                for (int j = 1; j < sz / 64; j++) {
                    result[input_var]->array[j] = result[input_var]->array[0];
                }
            }
        }
        return simulate_eps_group(result, 1 << num_inputs, thread_id, &task[task_id]->fanin_cone, false);
    } 

  
    int extra_len = num_inputs - maxR;
    ull extra_values = 0;
    while (extra_values < (1LL << (extra_len))) {
        for (int i = 0; i < extra_len; i++) {
            int input_var = epcec_in[thread_id][i];
            ull val = extra_values & (1LL << (extra_len - i - 1));
            if (val != 0) val = ~(val = 0);
            if (result[thread_id][input_var] == nullptr) result[thread_id][input_var] = global_pool.allocate();
            for (int j = 0; j < result[thread_id][input_var]->m_size; j++) {
                result[thread_id][input_var]->array[j] = val;
            }
        }
        int sz = 1 << maxR;
        int unit = sz;
        for (int i = extra_len; i < num_inputs; i++) {
            int input_var = epcec_in[thread_id][i];
            if (result[thread_id][input_var] == nullptr) result[thread_id][input_var] = global_pool.allocate();
            unit >>= 1;
            if (unit >= 64) {
                const ull all_zero = 0;
                const ull all_one = ~all_zero;
                for (int j = 0; j < sz / 64; j++) {
                    int value = (j * 64 / unit) % 2;
                    if (value) result[thread_id][input_var]->array[j] = all_one;
                    else result[thread_id][input_var]->array[j] = all_zero;
                }
            } 
            else {
                for (int j = 0; j < 64; j++) {
                    int value = (j >> (num_inputs - i - 1)) & 1;
                    if (value) result[thread_id][input_var]->reset(j);
                    else result[thread_id][input_var]->set(j);
                }
                for (int j = 1; j < sz / 64; j++) {
                    result[thread_id][input_var]->array[j] = result[thread_id][input_var]->array[0];
                }
            }
        }
        if (worker[thread_id]->need_terminated) return -1;
        int res = simulate_eps_group(result[thread_id], 1 << maxR, thread_id, &task[task_id]->fanin_cone, true);
        if (worker[thread_id]->need_terminated) return -1;
        extra_values++;
        if (!res) {
            for (int i = 0; i < task[task_id]->fanin_cone.size(); i++) {
                int u = task[task_id]->fanin_cone[i];
                assert(result[thread_id][u] != nullptr);
                global_pool.release(result[thread_id][u]);
            }
            return 0;
        }
    }
    for (int i = 0; i < task[task_id]->fanin_cone.size(); i++) {
        int u = task[task_id]->fanin_cone[i];
        assert(result[thread_id][u] != nullptr);
        global_pool.release(result[thread_id][u]);
    }
    return 1;
}

bool HydraCEC::logic_simulation() {
    int R, w;
    if (rounds > 16) {
        rounds = 1 << (rounds - 16);
        R = 16;
    } 
    else {
        R = rounds;
        rounds = 1;
    }
    w = 1ll << R;

    Bitset** result = new Bitset*[maxvar + 1];
    std::queue<int> q;
    int o = output >> 1;

    std::vector<std::vector<int>> classes;
    classes.push_back(std::vector<int>());

    for (int i = 1; i <= maxvar; i++) {
        result[i] = new Bitset();
        result[i]->allocate(w);
        int c = cell[i].gate;
        if (!c || gate[c].type == UNUSE) continue;
        classes[0].push_back(i);
    }

    int *fanouts = new int[maxvar + 1];
    for (int rd = 0; rd < rounds; rd++) {
        std::unordered_map<int, ull> HashV;
        for (int i = 1; i <= maxvar; i++) {
            topo_counter[i] = 0;
            fanouts[i] = inv_V[i].size();
        }
        for (int i = 0; i < inputs; i++) {
            int input_var = input[i];
            result[input_var]->random();
            result[input_var]->hash();
            HashV[input_var] = result[input_var]->hashval;
            q.push(input_var);
        }
        while (!q.empty()) {     
            int u = q.front();
            q.pop();
            for (int i = 0; i < inv_C[u].size(); i++) {
                int c = inv_C[u][i];
                int v = abs(gate[c].out);
                topo_counter[c]++;
                assert(gate[c].ins == 2);
                if (topo_counter[c] == gate[c].ins) {
                    q.push(v);
                    int l1 = gate[c][0], l2 = gate[c][1];
                    int v1 = abs(l1), v2 = abs(l2);
                    fanouts[v1]--;
                    fanouts[v2]--;
                    if (gate[c].type ==  And)
                        result[v]->ands(*result[v1], *result[v2], gate[c].out, l1, l2);
                    else if (gate[c].type ==  Xor)
                        result[v]->xors(*result[v1], *result[v2], gate[c].out, l1, l2);
                    result[v]->hash();
                    ull hval = result[v]->hashval;
                    HashV[v] = hval;
                }
            }
        }


        std::vector<std::vector<int>> _classes;
        for (int i = 0; i < classes.size(); i++) {
            std::vector<int> &c = classes[i];
            std::unordered_map<ull, std::vector<int>> mp;
            for (int j = 0; j < c.size(); j++) {
                int var = c[j];
                mp[HashV[var]].push_back(var);
            }

            for (auto& [k, v] : mp) {
                if (v.size() <= 1) continue;
                if (v.size() >= 20 && rd == rounds - 1) continue;
                _classes.push_back(v);
            }
        }
        classes = _classes;
        Bitset& res = *result[o];
        if (output & 1) res.flip();
        for (int i = 0; i < w; i++) {
            if (res[i] == 0) continue;
            int input_vector[inputs];
            for (int j = 0; j < inputs; j++) {
                input_vector[j] = (*result[input[j]])[i];
            }
            return false;
        }
    }

    for (int i = 1; i <= maxvar; i++) {
        assert(result[i]->array != nullptr);
        delete result[i];
    }
    delete[] result;
    delete[] fanouts;
    for (auto& V : classes) {
        for (int j = 0; j < V.size(); j++) {
            for (int k = j + 1; k < V.size(); k++) {
                equal_pairs.push_back(std::make_pair(std::max(topo_index[V[j]], topo_index[V[k]]), std::make_pair(V[j], V[k])));
            }
        }
    }
    sort(equal_pairs.begin(), equal_pairs.end());
    return true;
}
