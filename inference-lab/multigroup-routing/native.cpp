// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Edgar Uribe
// Synthetic CPU microbenchmark. Inputs are trusted and validated by construction.
// Simulation generator only. This code is neither constant-time nor a deployment API.
#include <array>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <random>
#include <vector>

namespace {
using std::uint8_t;
using std::uint16_t;
using std::uint32_t;
using std::uint64_t;
constexpr unsigned all = 1023;
struct Block {
    uint16_t r[3];  // One bit per group, least significant bit is group zero.
    uint8_t g[3];   // Live group at each position.
    uint8_t x;      // Three live bits, least significant bit is position zero.
};
struct Distribution {
    uint32_t denominator, threshold;
    uint16_t ends[7];
    uint8_t fixed;
};
#include "rows.h"

inline unsigned product(const Block &b) {
    unsigned out=0;
    for(unsigned i=0;i<3;++i)
        out |= unsigned((b.r[i] | (1u << b.g[i]))==all) << i;
    return out & b.x;
}
inline unsigned state(const Block &b) {
    unsigned m[3];
    for(unsigned i=0;i<3;++i){
        unsigned bit=1u << b.g[i];
        m[i]=(b.r[i] & ~bit) | (((b.x >> i)&1u) << b.g[i]);
    }
    if((m[0]|m[1]|m[2])!=all) return 0;
    const unsigned full=m[0]&m[1]&m[2];
    if(full==all) return 1;
    // No empty group here. Parity after removing triples flags singletons.
    const unsigned ones=m[0]^m[1]^m[2]^full;
    const unsigned a=__builtin_popcount(ones);
    const unsigned t=10-a-__builtin_popcount(full);
    const unsigned family=classes[a*11+t];
    const unsigned lab=100*b.g[0]+10*b.g[1]+b.g[2];
    // Classify each active group by total minus one in base 3.
    const auto digit=[&](unsigned g){
        return 1u+((full>>g)&1u)-((ones>>g)&1u);
    };
    const unsigned z=digit(b.g[0])+3*digit(b.g[1])+9*digit(b.g[2]);
    return rows[offsets[lab]+64*z+8*family+b.x];
}
inline unsigned select(const Distribution &d,unsigned q) {
    unsigned out=0;
    for(unsigned i=0;i<7;++i)out += q>=d.ends[i];
    return out;
}
inline unsigned joint(const Block &b,std::mt19937 &coins) {
    const auto &d=dist[state(b)];
    if(d.denominator==1)return d.fixed;
    // For a uniform 32-bit word, each high-half bin has exactly the same
    // number of surviving words after discarding low halves < 2^32 mod den.
    uint64_t m;
    do { m=uint64_t(coins())*d.denominator; } while(uint32_t(m)<d.threshold);
    return select(d,unsigned(m>>32));
}
using Timer=std::chrono::steady_clock;
template<bool balance>
void run(const std::vector<Block> &v, std::vector<uint8_t> &out,
         std::mt19937 &coins, double *times) {
    const auto begin=std::clock();
    const auto start=Timer::now();
    for(std::size_t i=0;i<v.size();++i){
        if constexpr(balance)out[i]=uint8_t(joint(v[i],coins));
        else out[i]=uint8_t(product(v[i]));
    }
    const auto stop=Timer::now();
    const auto end=std::clock();
    times[0]=std::chrono::duration<double,std::nano>(stop-start).count()/v.size();
    times[1]=double(end-begin)*1e9/(double(CLOCKS_PER_SEC)*v.size());
}
} // namespace

// Verification functions accept one synthetic case at a time.
extern "C" unsigned inspect(unsigned label, unsigned x, unsigned r0,
                            unsigned r1, unsigned r2) {
    Block b={{uint16_t(r0),uint16_t(r1),uint16_t(r2)},
             {uint8_t(label/100),uint8_t(label/10%10),uint8_t(label%10)},uint8_t(x)};
    return state(b)*8+product(b);
}
extern "C" unsigned offset(unsigned lab){return offsets[lab];}
extern "C" unsigned pick(unsigned row,unsigned q){
    const auto &d=dist[row];
    return d.denominator==1 ? d.fixed : select(d,q);
}
extern "C" unsigned table_size(){
    return sizeof(rows)+sizeof(dist)+sizeof(offsets)+sizeof(classes);
}

extern "C" int timed(unsigned rate, unsigned size, unsigned reps, unsigned seed,
                     double *times, unsigned *counts) {
    std::vector<Block> v(size);
    std::vector<uint8_t> out(size);
    std::mt19937 data(seed);
    std::uniform_int_distribution<unsigned> digit(0,9),pct(0,99);
    for(auto &b:v){
        b.x=0;
        for(unsigned i=0;i<3;++i){
            b.g[i]=uint8_t(digit(data));
            b.x |= (pct(data)<rate) << i;
            unsigned bits=0;
            for(unsigned g=0;g<10;++g)bits |= (pct(data)<rate) << g;
            b.r[i]=uint16_t(bits);
        }
    }
    for(unsigned r=0;r<reps;++r){
        std::mt19937 coins(seed+1234567u+r);
        for(unsigned j=0;j<2;++j){
            unsigned which=j^(r&1);
            unsigned i=r*2+which;
            if(which)run<true>(v,out,coins,times+i*2);
            else run<false>(v,out,coins,times+i*2);
            unsigned short_count=0;
            for(unsigned k=0;k<size;++k){
                if(out[k]&~v[k].x)return -1;
                short_count+=__builtin_popcount(out[k]);
            }
            counts[i]=short_count;
        }
    }
    return 0;
}
