# SPDX-License-Identifier: MIT
"""Replay public historical counts on a deliberately modeled issuance grid."""
from datetime import date
from pathlib import Path
from statistics import mean
from csv import DictReader
import json
from plan import plan,replay,periodic,min_wait

def data():
    daily={}
    with open(Path(__file__).parent/'data/source.tsv') as f:
        for r in DictReader(f,delimiter='\t'):
            k=date.fromisoformat(r['date']); c=int(r['certs_issued'])
            if k in daily: assert daily[k]==c
            daily[k]=c
    z=sorted(daily.items())[-112:]
    assert all((v-u).days==1 for (u,c),(v,d) in zip(z,z[1:]))
    return z

def workload(scale,mixed):
    """2-hour slots. Scale factual daily counts, divide uniformly into 12 bins.
    All entries in a bin arrive at the candidate slot instant.
    160 h lifetime for short-lived scenario. Mixed run models 64-day issuance
    on the first four days (at least one entry per bin), then short-lived.
    """
    rows=[]
    for day,(dt,n) in enumerate(data()):
        a,b=divmod(scale*n,12)
        for j in range(12):
            t=12*day+j; life=768 if mixed and day<4 else 80
            rows.append((t,a+(j<b),t+life))
    return rows

def best_fixed(b,t,W,K,B,L,h=None):
    # Every full interval has new input since all bins have positive counts.
    # Include all possible cadences 1..W+1, every phase.
    out=[]
    for period in range(1,W+2):
        for phase in range(period):
            alloc,stats,ok=periodic(b,t,W,K,B,period,phase,L,h)
            if ok:
                out.append((stats['landmarks'],stats['active'],stats['mean_wait'],
                            period,phase,stats))
    return min(out) if out else None

def least_cap(b,t,W,B,L,h=None):
    low=-1; high=len(b)
    sol,_=plan(b,t,W,high,B,L,h)
    if sol is None: return None,None
    while high-low>1:
        k=(low+high)//2
        cur,_=plan(b,t,W,k,B,L,h)
        if cur is None: low=k
        else: high=k;sol=cur
    return high,sol

def fixed_cap(b,t,W,B,L,h=None):
    out=[]
    for per in range(1,W+2):
        for phase in range(per):
            a,s,ok=periodic(b,t,W,len(t),B,per,phase,L,h)
            if ok:
                out.append((s['active'],s['landmarks'],s['mean_wait'],per,phase,s))
    return min(out) if out else None

def cycle_summary(cycle):
    cap_edges=sum(e.label=='active state' for e in cycle)
    return dict(weight=sum(e.bound for e in cycle),active_edges=cap_edges,
                length=len(cycle),wait_edges=sum(e.label=='wait' for e in cycle),
                proof_edges=sum(e.label=='proof cap' for e in cycle),depth_edges=sum(e.label=='exact depth' for e in cycle))

if __name__=='__main__':
    daily=data()
    print(json.dumps(dict(first=str(daily[0][0]),last=str(daily[-1][0]),days=len(daily),
                    daily_min=min(c for a,c in daily),daily_max=max(c for a,c in daily),
                    daily_mean=mean(c for a,c in daily)),sort_keys=True),flush=True)
    for scale,mixed,W,h in [(1,False,11,20),(9,False,5,21),(9,False,5,22),
                              (9,False,11,23),(9,True,5,22)]:
        b=workload(scale,mixed); t=list(range(b[-1][0]+W+1)); L=max(e-a for a,c,e in b)
        print("scenario",scale,mixed,"wait",W,"depth",h,"max-life",L,flush=True)
        for method,B,H in [('count',2**h,None),('exact',2**(h+1),h)]:
            baseline=fixed_cap(b,t,W,B,None,H); draft=fixed_cap(b,t,W,B,L,H)
            print(method,"fixed exact expiry",baseline,"fixed max-lifetime",draft,flush=True)
            K,s=least_cap(b,t,W,B,None,H)
            assert s is not None
            p,cyc=plan(b,t,W,K-1,B,None,H)
            assert p is None
            summary=cycle_summary(cyc)
            assert summary['active_edges']>0
            assert (summary['weight']+summary['active_edges'])>=0
            ok,stats=replay(b,s,W,K,B,None,H); assert ok and stats['depth']<=h
            print(method,"minimum-cap",K,"cycle",summary,"stats",stats,flush=True)
            if baseline:
                q,_=plan(b,t,W,baseline[0],B,None,H)
                print(method,"same-cap-opt",replay(b,q,W,baseline[0],B,None,H)[1],flush=True)
                low=best_fixed(b,t,W,K,B,L,H)
                print(method,"fixed max-lifetime at optimal cap",low,flush=True)
