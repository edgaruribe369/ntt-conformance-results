# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check mandatory core and additional hard-implied unknown receipts."""
from replay import *
def check(migration,prior):
    impl=load_impl(prior);topo,mat,_=input_data(migration)
    _,_,parents,rows,_=model(topo,mat);cl=impl.closure(parents)
    for r in rows:r['red']=impl.reduced([r['exit']],cl)[0]
    ans=[]
    for policy in ('hybrid_kex','pq_auth','joint'):
        for pct in (0,5,10,20,25,50):
            K=[r['red'] for r in rows if r['mask']>=pct and not r['measured'][policy]]
            U=[r['red'] for r in rows if r['mask']<pct]
            assert all(K)
            S=set().union(*(cl[next(iter(r))] for r in K if len(r)==1))
            C=set().union(*(set.intersection(*(set(cl[e]) for e in row)) for row in K))
            assert S==C
            def implied(row):
                excluded={i for i,anc in enumerate(cl) if row&anc}
                return any(k<=excluded for k in K)
            extra=sum(not r&C and implied(r) for r in U)
            ans.append({'policy':policy,'mask_pct':pct,'singleton_core':len(S),'full_core':len(C),
                        'residual_unknown':sum(not r&C for r in U),'extra_hard_implied':extra})
    return ans
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--migration',type=Path,default=ROOT.parent/'migration-readiness')
    p.add_argument('--prior',type=Path,default=ROOT.parent/'fundamentals-prior'/'verify.py')
    args=p.parse_args()
    print(json.dumps(check(args.migration,args.prior),indent=2))
