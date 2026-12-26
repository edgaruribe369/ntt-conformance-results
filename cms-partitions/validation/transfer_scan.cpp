// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
// Direct scan of every payload, recipient count, price and balanced copy count.
// Independent of monotonicity, affine interval construction and crossing rules.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>

constexpr int N=39;
constexpr int L=1<<20;
constexpr int prices[]={1,4,16};
constexpr int widths[]={475,1224};

int tagged(int x) {
    assert(x>=0 && x<(1<<24));
    return x+2+(x>=128)+(x>=256)+(x>=65536);
}

int wire(int plaintext,int headers) {
    int data=tagged(11+32+tagged(plaintext));
    int auth=tagged(3+tagged(headers)+data+18);
    return tagged(13+tagged(auth));
}

struct Peak {
    int n=0, p=0, from=0, to=0, delta=0, baseline=1;
    void consider(int count,int payload,int old_m,int new_m,int old_cost,int new_cost) {
        int diff=old_cost-new_cost;
        assert(diff>=0);
        // All costs are below 39*17*(L+39*1224+200), products fit int64.
        if(int64_t(diff)*baseline>int64_t(delta)*old_cost) {
            n=count; p=payload; from=old_m; to=new_m; delta=diff; baseline=old_cost;
        }
    }
    void show(int price,const char* tie) {
        int g=std::gcd(delta,baseline);
        std::cout<<price<<' '<<tie<<' '<<n<<' '<<p<<' '<<from<<' '<<to<<' '
                 <<baseline<<' '<<baseline-delta<<' '<<delta/g<<'/'<<baseline/g<<'\n';
    }
};

struct Choice {
    int width, groups, extras;
};
Choice table[N+1][N+1];

int main() {
    Peak peak[3][3];
    int changed[3]={}, reverse[3]={};
    int bytes[2][N+2]={};
    for(int n=1;n<=N;n++) for(int m=1;m<=n;m++)
        table[n][m]={n/m,m-n%m,n%m};
    for(int p=1;p<=L;p++) {
        for(int k=0;k<2;k++) for(int size=1;size<=N;size++)
            bytes[k][size]=wire(p,widths[k]*size);
        for(int n=1;n<=N;n++) {
            int old[3]={INT32_MAX,INT32_MAX,INT32_MAX};
            int target[3]={INT32_MAX,INT32_MAX,INT32_MAX};
            int target_m[3]={};
            int take[3][3]={},take_m[3][3]={};
            for(int m=1;m<=n;m++) {
                const auto [s,q,r]=table[n][m];
                const int rextra=r*bytes[0][s+1], mextra=r*bytes[1][s+1];
                const int rsum=q*bytes[0][s]+rextra, msum=q*bytes[1][s]+mextra;
                for(int i=0;i<3;i++) {
                    const int rc=(s+prices[i])*rsum+rextra;
                    const int mc=(s+prices[i])*msum+mextra;
                    if(mc<target[i]) {target[i]=mc; target_m[i]=m;}
                    if(rc<old[i]) {
                        old[i]=rc;
                        for(int j=0;j<3;j++) {take[i][j]=mc; take_m[i][j]=m;}
                    } else if(rc==old[i]) {
                        // smallest m, best transferred cost, worst transferred cost
                        int j=(mc<take[i][1]) ? 1 : ((mc>take[i][2]) ? 2 : 0);
                        if(j) {take[i][j]=mc; take_m[i][j]=m;}
                    }
                }
            }
            for(int i=0;i<3;i++) {
                changed[i]+=(take_m[i][0]!=target_m[i]);
                reverse[i]+=(take_m[i][0]>target_m[i]);
            }
            for(int i=0;i<3;i++) for(int j=0;j<3;j++)
                peak[i][j].consider(n,p,take_m[i][j],target_m[i],take[i][j],target[i]);
        }
    }
    for(int i=0;i<3;i++) {
        std::cout<<prices[i]<<" counts "<<changed[i]<<' '<<reverse[i]<<'\n';
        peak[i][0].show(prices[i],"smallest");
        peak[i][1].show(prices[i],"best");
        peak[i][2].show(prices[i],"worst");
    }
}
