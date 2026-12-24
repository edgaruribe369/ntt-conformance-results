# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare a fixed-capacity feasibility solve with the previous graph methods."""
import csv,sys,platform
from itertools import product
from time import perf_counter_ns,process_time_ns
from statistics import median
from envelope import Step,observe,compile,minimum,solve,prepare,query,check_policy
from reference import causal,oracle

def case(h):
    return [[Step(7,(0,0,0,0))]+[Step(7,(6,5,1,2) if b==0 else (2,1,5,6)) for b in bits]
            for bits in product(range(2),repeat=h)]

def timed(fn,reps=5):
    wall=[];cpu=[];result=None
    for _ in range(reps):
        a=perf_counter_ns();b=process_time_ns()
        result=fn()
        cpu.append((process_time_ns()-b)/1e6);wall.append((perf_counter_ns()-a)/1e6)
    return result,median(cpu),median(wall)

def run():
    w=csv.writer(sys.stdout,lineterminator="\n")
    w.writerow("depth leaves delay info_nodes max_physical_per_info cells vertices edges K envelope_compile_cpu envelope_compile_wall envelope_decide_cpu envelope_decide_wall envelope_policy_cpu envelope_policy_wall graph_build_cpu graph_build_wall generic_cpu generic_wall eliminate_cpu eliminate_wall cached_query_1000_cpu cached_query_1000_wall scans pairs".split())
    for delay,maxh in [(0,11),(1,10),(3,9)]:
        for h in range(3,maxh+1):
            paths=case(h);msg=observe(paths,delay);kind='AABB';base=[0]*4
            p,b1,b2=timed(lambda:compile(paths,msg,kind))
            K,_=minimum(p,base)
            cap=[K]*4
            got,d1,d2=timed(lambda:solve(p,cap))
            with_policy,p1,p2=timed(lambda:solve(p,cap,recover=True))
            assert got.feasible and with_policy.feasible and check_policy(paths,msg,kind,cap,cap,p,with_policy.policy)
            assert not solve(p,[K-1]*4).feasible
            prepared=prepare(p,cap)
            # Alternating stocks that do and do not admit the entire plan.
            qseq=[cap if i%2 else [0]*4 for i in range(1000)]
            answers,q1,q2=timed(lambda:[query(prepared,s).feasible for s in qseq])
            assert answers==[bool(i%2) for i in range(1000)]
            g,g1,g2=timed(lambda:causal.build(paths,msg,base,kind))
            bf,r1,r2=timed(lambda:oracle.bellman_ford(g,K))
            el,e1,e2=timed(lambda:causal.solve(g,K))
            assert bf[0] and el.policy is not None
            assert causal.simulate(paths,g,base,kind,K,el.policy)
            w.writerow([h,len(paths),delay,len(p.nodes)-1,max(len(n.prefixes) for n in p.nodes),got.cells,len(g.names),len(g.edges),K,*[round(t,6) for t in (b1,b2,d1,d2,p1,p2,g1,g2,r1,r2,e1,e2,q1,q2)],bf[1],el.pairs])
            sys.stdout.flush()

if __name__=="__main__":run()
