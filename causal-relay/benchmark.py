# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Single-process local timings for constructed complete binary receipt trees."""
import csv,sys
from itertools import product
from time import perf_counter_ns
from statistics import median
from causal import Step,observe,build,minimum,solve,simulate,verify_negative
from oracle import bellman_ford


def make_case(h):
    return [[Step(7,(0,0,0,0))]+[
        Step(7,(6,5,1,2) if b==0 else (2,1,5,6)) for b in bits
    ] for bits in product(range(2),repeat=h)]


def elapsed(fn,reps=3):
    times=[]
    result=None
    for _ in range(reps):
        t=perf_counter_ns()
        result=fn()
        times.append((perf_counter_ns()-t)/1e6)
    return result,median(times)


def main():
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['branch_depth','leaves','info_nodes','vertices','edges','K','max_front',
                     'build_ms','eliminate_pairs','eliminate_ms','generic_scans','generic_ms',
                     'bad_proof_terms','bad_capacity_eliminate_ms'])
    for h in range(3,11):
        paths=make_case(h)
        messages=observe(paths)
        g,build_ms=elapsed(lambda:build(paths,messages,[0]*4,'AABB'))
        K,p,proof,*_=minimum(g)
        assert simulate(paths,g,[0]*4,'AABB',K,p)
        verify_negative(g,K-1,proof)
        good,elim_ms=elapsed(lambda:solve(g,K))
        bad,bad_ms=elapsed(lambda:solve(g,K-1))
        generic,gen_ms=elapsed(lambda:bellman_ford(g,K))
        assert generic[0] and good.policy is not None and bad.policy is None
        verify_negative(g,K-1,bad.proof)
        writer.writerow([h,len(paths),len(g.block_sizes)-1,len(g.names),len(g.edges),K,
                         good.max_front,round(build_ms,3),good.pairs,round(elim_ms,3),
                         generic[1],round(gen_ms,3),len(bad.proof),round(bad_ms,3)])
if __name__=='__main__':
    main()
