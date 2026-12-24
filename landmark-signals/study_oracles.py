# SPDX-License-Identifier: MIT
from signals import optimize
from oracle import milp_oracle, expanded_options
from study import scenario,input_weights
from tests import small

def run():
    # Validate the event sweep against literally all ticks in small cases.
    for seed in range(100):
        r,t=small(seed,1+seed%3)
        full,*_=expanded_options(r,t,events=False)
        sparse,*_=expanded_options(r,t,events=True)
        for a,b in zip(full,sparse):
            assert {row[1:] for row in a}=={row[1:] for row in b}
    checks=0
    for source,weights in input_weights().items():
        for mode,seed in [('independent',3),('branch',9),('isolated',15)]:
            root,now=scenario(weights,seed,mode)
            best=optimize(root,now,64)
            for budget in (10,20,30,64):
                oracle=milp_oracle(root,now,budget,compress_by_expansion=True,events=True)
                assert oracle==best[budget][0],(source,mode,seed,budget,oracle,best[budget])
                checks+=1
    print("Independent event-sweep equivalence on complete option sets: 100 instances")
    print("Real-data-weighted modeled workloads with matching independent MILP optima:",checks)
    print("MILP columns independently expand timestamp groups into per-record coverage.")
    print("All checks passed")

if __name__=='__main__':
    run()
