// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
// Independent client-level check for a single unavailable object.
// Each input row: number of clients, max menu size, price, full bytes,
// then one candidate size per client (the candidate starts at that client).
#include <algorithm>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

using Int = long long;
struct State {
    Int best, second; // costs; best wins ties by earlier selection
    Int g, j, h;      // ordinary, best absent, any other absent
};

static bool dominates(const State &a, const State &b) {
    return a.g >= b.g && a.j >= b.j && a.h >= b.h;
}

int main() {
    int n, k;
    Int price, full;
    while (std::cin >> n >> k >> price >> full) {
        if(n<0 || n>136 || k<0 || k>6 || full<1 || full>10000000 ||
           price<0 || price>1000) return 2;
        std::vector<std::vector<State>> layer(k+1);
        layer[0].push_back({full,full,0,0,0});
        for (int i=0;i<n;i++) {
            Int cost;
            if (!(std::cin >> cost) || cost<1 || cost>=full) return 3;
            for (int s=std::min(k,i+1);s>=1;s--) {
                // Skip leaves the current states as they are. A state
                // that uses today's offer is pruned only against others
                // that also use it. Distinct objects may have equal sizes.
                std::map<std::pair<Int,Int>,std::vector<State>> frontier;
                for (auto v:layer[s-1]) {
                    if (cost<v.best) {
                        v.h=std::min(v.h,v.j);
                        v.j=v.g;
                        v.second=v.best;
                        v.best=cost;
                    } else {
                        v.second=std::min(v.second,cost);
                    }
                    v.g-=price*cost; v.j-=price*cost; v.h-=price*cost;
                    auto &f=frontier[{v.best,v.second}];
                    if(std::any_of(f.begin(),f.end(),[&](State a){return dominates(a,v);})) continue;
                    f.erase(std::remove_if(f.begin(),f.end(),[&](State a){return dominates(v,a);}),f.end());
                    f.push_back(v);
                }
                for (const auto &row:frontier)
                    layer[s].insert(layer[s].end(),row.second.begin(),row.second.end());
                for (auto &v:layer[s]) {
                    v.g+=full-v.best;
                    v.j+=full-v.second;
                    v.h+=full-v.best;
                }
            }
        }
        Int nominal=0, robust=0;
        for (const auto &row:layer) for (auto v:row) {
            nominal=std::max(nominal,v.g);
            robust=std::max(robust,std::min(v.j,v.h));
        }
        std::cout << nominal << ' ' << robust << '\n';
    }
    return 0;
}
