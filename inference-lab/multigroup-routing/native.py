# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run 'python3 -B native.py > local-native.json' beside native.cpp.

Requires a local g++ C++17 compiler. Table generation, compilation, synthetic
data generation and correctness checks are outside the timed region. The
native benchmark writes one ordered three-bit output per input. A seeded
generator is used only for simulations. No model or external data are used.
"""
from collections import defaultdict
import ctypes as ct
from fractions import Fraction as F
from functools import lru_cache
from itertools import product,combinations_with_replacement
import json
from math import comb,prod,lcm
from pathlib import Path
import platform
from random import Random
from statistics import median,quantiles
import subprocess,tempfile

from balanced import plan
from reduced import law,predicted

HERE=Path(__file__).resolve().parent
G=10
SLOTS=3
SEED=20261222
BLOCKS=524288
PASSES=22
WARMUP=2
OPTIONS=['-std=c++17','-O3','-march=native','-fno-tree-vectorize',
         '-fno-tree-slp-vectorize','-fPIC','-shared']


def require(ok,why):
    if not ok:raise ArithmeticError(why)


def canonical(labels):
    groups=sorted(set(labels))
    return tuple(groups.index(g) for g in labels)


LABELS=list(product(range(G),repeat=SLOTS))
PATTERNS=sorted(set(map(canonical,LABELS)))
OFFSETS=[PATTERNS.index(canonical(x))*27*64 for x in LABELS]


def family(a,t):
    if a>=3:return 0
    if a==2:return 1
    if a==1:return 2 if t else 3
    if t==1:return 4
    if t==2:return 5
    return 6 if t>=3 else 7


def counts(pattern,mask):
    return tuple(sum((mask>>i)&1 for i,h in enumerate(pattern) if h==g)
                 for g in range(1+max(pattern)))


@lru_cache(None)
def reference(pattern,active,mins,mask):
    """Integrate the uniform subset choice in the Python controller."""
    if not min(mins):return (F(1),)+(F(0),)*7
    size=counts(pattern,7)
    live=counts(pattern,mask)
    p=plan(size,active,mins)[live]
    answer=[]
    for y in range(8):
        if y & ~mask:
            answer.append(F(0))
        else:
            v=counts(pattern,y)
            answer.append(p[v]/prod(comb(i,j) for i,j in zip(live,v)))
    require(sum(answer)==1 and min(answer)>=0,'conditional row')
    return tuple(answer)


def all_states():
    """Every positive active total and every nonzero inactive histogram."""
    for pid,s in enumerate(PATTERNS):
        g=1+max(s)
        sizes=counts(s,7)
        for active in product((1,2,3),repeat=g):
            for rest in combinations_with_replacement((1,2,3),G-g):
                totals=active+rest
                mins=tuple(sorted(totals)[:3])
                f=family(totals.count(1),totals.count(2))
                key=pid*27*64+64*sum((active[h]-1)*3**i for i,h in enumerate(s))+8*f
                yield s,sizes,totals,mins,key


def build(dst):
    rows=[0]*(len(PATTERNS)*27*64)
    ids={(F(1),)+(F(0),)*7:0,(F(0),)*7+(F(1),):1}
    cases=conditional=0
    test=[]
    for s,sizes,totals,mins,key in all_states():
        g=len(sizes)
        active=totals[:g]
        integrated=[F(0)]*8
        cases+=1
        for mask in range(8):
            live=counts(s,mask)
            m=F(1)
            for a,i,k in zip(sizes,active,live):
                if not 0<=i-k<=3-a:
                    m=F(0)
                    break
                m*=F(comb(3-a,i-k),comb(3,i))
            if not m:continue
            p=reference(s,active,mins,mask)
            row=ids.setdefault(p,len(ids))
            require(rows[key+mask] in (0,row),'table collision')
            rows[key+mask]=row
            conditional+=1
            for i,v in enumerate(p):integrated[i]+=m*v
            test.append((s,totals,mask,row))
        q=law(3,mins)
        require(all(v==q[i.bit_count()]/comb(3,i.bit_count())
                    for i,v in enumerate(integrated)),'target law')
    require(len(ids)<65536,'row code width')
    categories=[family(i,j) for i,j in product(range(11),repeat=2)]
    def decl(typ,name,values):
        return 'static constexpr '+typ+' '+name+'[]={'+','.join(map(str,values))+'};'
    lines=[decl('uint16_t','offsets',OFFSETS),decl('uint8_t','classes',categories),
           decl('uint16_t','rows',rows),'static constexpr Distribution dist[]={']
    denoms=[]
    for p in ids:
        d=lcm(*(z.denominator for z in p))
        denoms.append(d)
        require(d<=65535,'threshold width')
        cum=[int(sum(p[:j])*d) for j in range(1,8)]
        fixed=p.index(1) if d==1 else 0
        lines.append('{%d,%d,{%s},%d},'%(d,2**32%d,','.join(map(str,cum)),fixed))
    lines.append('};')
    dst.write_text('\n'.join(lines)+'\n')
    stats=dict(ordered_label_codes=len(LABELS),order_patterns=len(PATTERNS),
               positive_histogram_cases=cases,positive_input_rows=conditional,
               unique_distributions=len(ids),largest_denominator=max(denoms))
    return ids,denoms,test,stats


def bind(path):
    lib=ct.CDLL(str(path))
    U=ct.c_uint
    for name,n in [('inspect',5),('offset',1),('pick',2),('table_size',0)]:
        fn=getattr(lib,name)
        fn.argtypes=[U]*n
        fn.restype=U
    lib.timed.argtypes=[U]*4+[ct.POINTER(ct.c_double),ct.POINTER(U)]
    lib.timed.restype=ct.c_int
    return lib


def verify(lib,ids,denoms,test,stats):
    for j,lab in enumerate(LABELS):
        require(lib.offset(j)==OFFSETS[j],'label order')
    for p,i in ids.items():
        hits=[0]*8
        for r in range(denoms[i]):hits[lib.pick(i,r)]+=1
        require(tuple(F(h,denoms[i]) for h in hits)==p,'integer selection')
    def inspect(labels,live,refs,row):
        code=100*labels[0]+10*labels[1]+labels[2]
        data=lib.inspect(code,live,*refs)
        baseline=live
        for i,h in enumerate(labels):
            if (refs[i] | (1<<h))!=1023:baseline &= ~(1<<i)
        require(data==8*row+baseline,'state mapping')
    for s,totals,live,row in test:
        refs=[0]*3
        left=list(totals)
        for i,h in enumerate(s):
            left[h]-=(live>>i)&1
        for i,h in enumerate(s):
            for g in range(G):
                if g!=h and left[g]:
                    refs[i]|=1<<g
                    left[g]-=1
        require(sum(left)==0,'reference completion')
        inspect(s,live,refs,row)
    # Exercise unused bits, inactive permutations, zeros and actual group labels.
    rng=Random(SEED)
    extra=0
    for labels in LABELS:
        for z in range(8):
            refs=[rng.getrandbits(G) for _ in range(3)]
            totals=tuple(sum((z>>i)&1 if h==g else (refs[i]>>g)&1
                             for i,h in enumerate(labels)) for g in range(G))
            active=tuple(totals[g] for g in sorted(set(labels)))
            row=ids[reference(canonical(labels),active,tuple(sorted(totals)[:3]),z)]
            inspect(labels,z,refs,row)
            extra+=1
    stats.update(cdf_draws=sum(denoms),extra_fixtures=extra,table_bytes=lib.table_size())
    return stats


def summarize(v):
    q=quantiles(v,n=4,method='inclusive')
    return dict(median=round(median(v),5),q1=round(q[0],5),q3=round(q[2],5))


def experiment(lib,rate):
    t=(ct.c_double*(4*PASSES))()
    c=(ct.c_uint*(2*PASSES))()
    require(lib.timed(rate,BLOCKS,PASSES,SEED+rate,t,c)==0,'output support')
    require(len(set(c[::2]))==1,'baseline repeatability')
    records=[]
    for i in range(WARMUP,PASSES):
        times=[round(t[4*i+j],6) for j in range(4)]
        records.append(times+[c[2*i],c[2*i+1]])
    def stats(col):
        x=[r[col] for r in records]
        y=[r[col+2] for r in records]
        return dict(product=summarize(x),balanced=summarize(y),
                    paired_difference=summarize([b-a for a,b in zip(x,y)]))
    # Theory conditions on neither the sampled labels nor the realized bank.
    model=predicted(3,[F(rate,100)]*G)
    gain=3*(model['product']-model['reduced_optimum'])
    return dict(short_probability=rate/100,wall_ns_per_block=stats(0),
                process_ns_per_block=stats(1),expected_heads_saved_per_block=round(float(gain),8),
                median_wall_ns_per_expected_head_saved=round(
                    stats(0)['paired_difference']['median']/float(gain),5),
                passes=records)


def main():
    with tempfile.TemporaryDirectory(dir='.') as tmp:
        root=Path(tmp).resolve()
        values=build(root/'rows.h')
        f=root/'bench.so'
        subprocess.run(['g++',*OPTIONS,'-I',str(root),str(HERE/'native.cpp'),'-o',str(f)],
                       cwd=root,check=True)
        lib=bind(f)
        tests=verify(lib,*values)
        runs=[experiment(lib,r) for r in (50,80,95,99)]
    return dict(scope='Scalar C++17 simulation, three slots and ten groups. One ordered pair of passes on the same fixture per repetition. Even passes product first. The timed loop reads packed labels, live masks and reference masks and stores output masks. It includes balanced sampling, excludes fixture preparation, reference acquisition, table construction, compilation, support checks and model work.',
                caveats='Seeded simulation coins only. Runtime depends on the host. The benchmark makes no constant-time or end-to-end latency claim. Break-even divides paired median wall overhead by theoretical mean conditional evaluations saved on the one-or-ten model. It assumes additive costs.',
                inputs='Independent uniform labels, live and reference bits independently short with the specified common probability. Fixed fixture per rate. Fresh controller seed on each pass.',
                architecture=platform.machine(),compiler=subprocess.check_output(
                    ['g++','-dumpfullversion'],text=True).strip(),flags=OPTIONS,
                seed=SEED,blocks_per_pass=BLOCKS,warmup_pairs=WARMUP,measured_pairs=PASSES-WARMUP,
                columns=['product_wall_ns','product_process_ns','balanced_wall_ns',
                         'balanced_process_ns','product_shorts','balanced_shorts'],
                tests=tests,runs=runs)


if __name__=='__main__':print(json.dumps(main(),indent=2))
