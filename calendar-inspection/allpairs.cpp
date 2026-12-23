// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
// Batch replay for the records in compare.py. Inputs are bounded by that driver.
#include <algorithm>
#include <iostream>
#include <vector>
using namespace std;
using Int=long long;
struct Entry {int a,b; Int c;};

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n,g,k,w,base,budget;
    Int p,floor;
    while(cin>>n>>g>>k>>w>>base>>p>>floor>>budget){
        if(n<2 || k<2 || g<1 || base<0 || base>g || w<0 || budget<0) return 2;
        vector<Int> t(n),a(n),v(n);
        for(int i=0;i<n;++i) {
            if(!(cin>>t[i]>>a[i]>>v[i]) || (i && t[i]<=t[i-1])) return 3;
        }
        for(int i=n-1;i>0;--i) v[i-1]=max(v[i],v[i-1]);
        auto lookup=[&](int delta){
            vector<int> jump(n+1,n);
            int j=0;
            for(int i=0;i<n;++i){
                j=max(i+1,j);
                while(j<n && t[j]-t[i]<delta) ++j;
                jump[i]=j;
            }
            return jump;
        };
        auto gap=lookup(g), physical=lookup(base), quota=lookup(w);
        const Int inf=t.back()+1;
        t.push_back(inf);
        using Rows=vector<vector<Entry>>;
        vector<Rows> table(budget+1, Rows(k,vector<Entry>(n)));
        vector<Int> worst(budget+1,floor);
        for(auto &b:table) for(int i=0;i<n;++i) b[0][i]={i,i,t[i]};
        vector<int> shared(n);
        int len=n;
        for(int d=1; d<n && len>0; ++d){ // d is zero-based rank
            for(int b=0; b<=budget; ++b){
                auto &now=table[b][d%k];
                auto &pre=table[b][(d-1)%k];
                int pos=0;
                for(int i=0;i<len;++i){
                    Entry z={gap[pre[i].a],physical[pre[i].b],pre[i].c+g};
                    if(d>=k){
                        z.b=max(z.b,quota[now[i].b]);
                        z.c=max(z.c,now[i].c+w);
                    }
                    z.c=min(z.c,inf);
                    // All three earliest times are monotone in the initial index.
                    while(pos<n && t[pos]<z.c) ++pos;
                    int end=max({z.a,z.b,pos});
                    if(end==n && b==0){len=i;break;}
                    if(end<n) worst[b]=max(worst[b],a[i]+v[end]+(d-1)*p);
                    if(b){
                        int u=shared[i]; // prior budget's free end
                        z.a=max(z.a,u);
                        z.b=max(z.b,u);
                        z.c=max(z.c,t[u]);
                    }
                    shared[i]=end;
                    now[i]=z;
                }
            }
        }
        for(auto x:worst) cout<<x<<' ';
        cout<<'\n';
    }
}
