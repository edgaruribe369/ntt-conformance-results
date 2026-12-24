# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Deliberately expensive prerequisite sensitivity; synthetic costs only."""
from replay import *
def control(migration,prior):
    impl=load_impl(prior);topo,mat,provenance=input_data(migration)
    edges,services,parents,rows,cost=model(topo,mat)
    cl=impl.closure(parents)
    for r in rows:r['red']=impl.reduced([r['exit']],cl)[0]
    legal,candidates,_=independent_axis_oracle(edges,services,rows,cost)
    policy,pct,price='joint',10,1
    structure,K,U,mult=structural(rows,cl,impl,policy,pct)
    forced=set().union(*(r for r in K if len(r)==1))
    e=next(i for i in range(0,len(parents),2) if i not in forced)
    expensive_cost=list(cost);expensive_cost[e]=1000
    ep=e//4;axis=(e%4)//2
    c2=[list(x) for x in candidates]
    c2[axis]=[(flags,base+(1000-cost[e])*int(p[ep]>=1),p) for flags,base,p in c2[axis]]
    def solve(rs):
        _,K,U,mult=structural(rs,cl,impl,policy,pct)
        got,cov,visited,solved=impl.cut_cover(parents,K,U,expensive_cost,[price*x for x in mult])
        result=evaluate_solution(got,rs,policy,pct,expensive_cost,price)
        oracle=enumerate_oracle(c2,rs,policy,pct,[price])
        assert result['value']==oracle['minimum_objectives'][str(price)]
        return result,got[1],oracle,(cov,visited,solved)
    initial,H,oracle,counters=solve(rows)
    assert initial['hidden_failure_count']>0 and e not in H
    revealed=[r for r in rows if r['mask']<pct and not r['red']&H]
    new_rows=[{**r,'mask':100} if r in revealed else r for r in rows]
    posterior,H2,oracle2,counters2=solve(new_rows)
    return {'scope':'deliberate synthetic cost sensitivity, actual held receipt outcomes from existing measured TLS table',
            'mask_pct':pct,'test_price':price,'expensive_first_event':f'{services[ep]}/'+('K1' if axis==0 else 'A1'),
            'ordinary_first_cost':cost[e],'replacement_cost':1000,
            'initial':initial,'initial_oracle':oracle,'initial_cover_branches_cuts':counters,
            'revealed_receipts':len(revealed),'revealed_failures':sum(not r['measured'][policy] for r in revealed),
            'posterior':posterior,'posterior_oracle':oracle2,'posterior_cover_branches_cuts':counters2,
            'note':'The planned held receipts were revealed, all actual outcomes from the hidden measured table. Failed results become hard rows. Cost 1000 intentionally stresses conditional semantics and is not a real-world estimate.'}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--migration',type=Path,default=ROOT.parent/'migration-readiness')
    p.add_argument('--prior',type=Path,default=ROOT.parent/'fundamentals-prior'/'verify.py')
    args=p.parse_args()
    print(json.dumps(control(args.migration,args.prior),indent=2))
