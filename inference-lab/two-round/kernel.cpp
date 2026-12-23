// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
// Independent C++ implementation. FP64 throughout. No network calls.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

static inline void scores(int h, int n, const int64_t* ids, const double* e,
                          const double* q, const double* w, const double* b, double* out) {
  double attention[36],pool[64]={},peak=-std::numeric_limits<double>::infinity();
  for(int i=0;i<n;i++) {
    const double* tok=e+64*ids[i];
    double z=0;
    for(int d=0;d<64;d++) z+=tok[d]*q[h*64+d];
    attention[i]=z;
    if(z>peak) peak=z;
  }
  double total=0;
  for(int i=0;i<n;i++) {
    double a=std::exp(attention[i]-peak);
    total+=a;
    const double* tok=e+64*ids[i];
    for(int d=0;d<64;d++) pool[d]+=a*tok[d];
  }
  int k=h?15:10;
  std::copy_n(b+h*15,k,out);
  for(int d=0;d<64;d++) {
    const double* weight=w+15*(64*h+d);
    double a=pool[d]/total;
    for(int j=0;j<k;j++) out[j]+=a*weight[j];
  }
}

extern "C" int run(int m, int vocab, int guard, const int64_t* x, const double* e,
                   const double* q, const double* w, const double* b, int* result) {
  int exits=0;
  for(int i=0;i<m;i++) {
    const auto row=x+36*i;
    int n=0;
    while(n<36&&row[n]) {
      if(row[n]<0||row[n]>=vocab) return -1;
      n++;
    }
    if(!n) return -1;
    double root[10],leaf[15];
    scores(0,n,row,e,q,w,b,root);
    if(guard) {
      int j=0;
      double second=-std::numeric_limits<double>::infinity();
      for(int r=1;r<10;r++) {
        if(root[r]>root[j]) {second=root[j]; j=r;}
        else if(root[r]>second) second=root[r];
      }
      if(root[j]-second>std::log(15.)+1.e-12) {
        scores(j+1,n,row,e,q,w,b,leaf);
        result[i]=j*15+int(std::max_element(leaf,leaf+15)-leaf);
        exits++;
        continue;
      }
    }
    double winner=-std::numeric_limits<double>::infinity();
    for(int j=0;j<10;j++) {
      scores(j+1,n,row,e,q,w,b,leaf);
      int k=int(std::max_element(leaf,leaf+15)-leaf);
      double sum=0;
      for(int a=0;a<15;a++) sum+=std::exp(leaf[a]-leaf[k]);
      double joint=root[j]-std::log(sum);
      if(joint>winner) {result[i]=15*j+k; winner=joint;}
    }
  }
  return exits;
}
