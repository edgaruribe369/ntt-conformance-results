// SPDX-License-Identifier: MIT
// Exact homogeneous cap-three planner. Batch of eight price tables,
// with the same tree, endpoints and policy domain. Values only.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using Val=std::array<int64_t,8>;
using Key=uint32_t;
using Tab=std::unordered_map<Key,Val>;

struct Planner {
    int root, size, B, B2;
    std::vector<std::vector<int>> child;
    std::vector<int> edge, end, count;
    Val e2,e3,ee3,g2,g3;
    uint64_t peak=0, ops=0;

    Key pack(int i,int j,int k) const {return i+B*j+B2*k;}
    std::array<int,3> unpack(Key x) const {
        int k=x/B2; x%=B2;int j=x/B; int i=x%B;return {i,j,k};
    }
    static void add(Tab& t,Key key,const Val& v) {
        auto found=t.try_emplace(key,v);
        if(!found.second)for(int s=0;s<8;++s)found.first->second[s]=std::max(found.first->second[s],v[s]);
    }
    static Val plus(const Val&a,const Val&b) {
        Val ret;for(int s=0;s<8;++s)ret[s]=a[s]+b[s];return ret;
    }
    static Val times(const Val&a,int d) {
        Val ret;for(int s=0;s<8;++s)ret[s]=a[s]*d;return ret;
    }
    int census(int v) {
        int n=end[v];for(auto w:child[v])n+=census(w);return count[v]=n;
    }
    Tab close(const Tab&t,int depth,int rem,int processed) {
        std::vector<Tab> layers(processed+1);
        for(auto &kv:t){auto x=unpack(kv.first);layers[x[0]+x[1]+x[2]].emplace(kv);}
        Tab ret;
        Val z2=times(g2,depth),z3=times(g3,depth);
        for(int c=processed;c>=0;--c) {
            for(auto &kv:layers[c]) {
                ++ops;
                auto x=unpack(kv.first);int i=x[0],j=x[1],k=x[2];
                if(i+2*j+k<=rem)add(ret,kv.first,kv.second);
                if(i>=2)add(layers[c-2],pack(i-2,j,k),plus(kv.second,z2));
                if(j>=2)add(layers[c-1],pack(i,j-2,k+1),kv.second);
                if(j&&k)add(layers[c-2],pack(i,j-1,k-1),plus(kv.second,z3));
            }
            layers[c].clear();
        }
        peak=std::max<uint64_t>(peak,ret.size());return ret;
    }
    Tab visit(int v,int depth,int N) {
        Tab t;
        t.emplace(0,Val{});int processed=0;
        if(end[v]) {t.emplace(pack(1,0,0),Val{});t.emplace(pack(0,1,0),Val{});processed=1;}
        for(auto w:child[v]) {
            if(!count[w]) continue;
            Tab h=visit(w,depth+edge[w],N), q;
            for(auto &a:t)for(auto& b:h){add(q,a.first+b.first,plus(a.second,b.second));++ops;}
            processed+=count[w];
            t=close(q,depth,N-processed,processed);
        }
        Tab out;
        for(auto &kv:t) {
            auto x=unpack(kv.first);int i=x[0],j=x[1],k=x[2];
            if(i+2*j+k>N-count[v])continue;
            Val val=kv.second;
            for(int s=0;s<8;++s)val[s]+=edge[v]*(i*e2[s]+j*e3[s]+k*ee3[s]);
            out.emplace(kv.first,val);
        }
        return out;
    }
    Val run() {
        census(root);assert(count[root]<=200);
        B=count[root]+1;B2=B*B;
        Val total{};
        for(auto w:child[root])if(count[w])total=plus(total,visit(w,edge[w],count[w]).at(0));
        return total;
    }
};
int main() {
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    int cases;
    if(!(std::cin>>cases))return 1;
    for(int c=0;c<cases;++c) {
        Planner p;
        std::cin>>p.size>>p.root;
        p.child.resize(p.size);p.edge.resize(p.size);p.end.resize(p.size);p.count.resize(p.size);
        for(int v=0;v<p.size;++v) {
            int parent;
            std::cin>>parent>>p.edge[v]>>p.end[v];
            if(parent>=0)p.child[parent].push_back(v);
        }
        for(int s=0;s<8;++s) {
            int64_t a,b,d;std::cin>>a>>b>>d;
            assert(0<a&&a<=b&&b<=d);
            p.e2[s]=a-b;p.e3[s]=a-d;p.ee3[s]=2*a-d;
            p.g2[s]=2*a-b;p.g3[s]=3*a-d;
        }
        auto val=p.run();
        for(auto v:val)std::cout<<v<<' ';
        std::cout<<p.peak<<' '<<p.ops<<'\n';
    }
}
