# SPDX-License-Identifier: MIT
"""Fixed historical membership snapshots and declared hypothetical rosters/prices."""
import json,statistics,random
from pathlib import Path
from batch import *
from collections import defaultdict

def datasets():
    data=json.loads(Path("data/release-membership.json").read_text())
    groups={}
    for group in ("node","python","pip","certifi"):
        rows=[r for r in data["rows"] if r["source"]==group or group=="python" and r["source"] in ("certifi","pip")]
        for r in rows:assert int(r["mask"],16).bit_count()==r["count"]
        states=sorted(set(int(r["mask"],16) for r in rows))
        n=len(states);full=(1<<n)-1
        masks=[sum(int(row>>j&1)<<i for i,row in enumerate(states)) for j in range(len(data["fingerprints"]))]
        changing=[m for m in masks if 0<m<full]
        groups[group]=(n,changing,dict(release_rows=len(rows),profiles=n,root_fingerprints=len(masks),
                             common=masks.count(full),nonuniversal=len(changing),distinct_nonuniversal=len(set(changing))))
    return groups

def main():
    # Fixed hypothetical bytes inspired by fixture sizes; not actual root lengths.
    prices=[2332,4685,5574,6892]
    R=random.Random(631794)
    groups=datasets();rows=[];checks=0
    for group in ("node","python"):
        n,changing,metadata=groups[group]
        for h in (2,4,8,16):
            for k in (8,16,32):
                for rep in range(16):
                    services=[[(m,R.choice(prices)) for m in R.sample(changing,k)] for _ in range(h)]
                    unbounded=sum(max(c for _,c in s) for s in services)
                    ub,y,q=independent_certificate(n,services,4)
                    base=independent_equal(n,services,4)
                    for b in (4000*h,5000*h,unbounded):
                        a=solve(n,services,b,4)
                        rows.append(dict(group=group,n=n,h=h,k=k,rep=rep,budget=b,budget_policy="full" if b==unbounded else str(b//h),
                            score=str(a["value"]),tau=None if a["cert"] is None else str(sum(a["cert"][0])),masks=len(a["masks"]),
                            peak=a["peak"],operations=a["operations"],cartesian=k**h,product_upper=round(float(ub),12),strict_proved=a["value"]>ub,
                            equal_split=round(base,12)))
                    if rep==0 and k==16 and h in (2,8):
                        z=solve(n,services,5000*h,4,method="dense")
                        a=solve(n,services,5000*h,4)
                        assert z["value"]==a["value"] and z["masks"]==a["masks"]
                        checks+=1
    summary=[]
    by=defaultdict(list)
    for a in rows:by[(a["group"],a["h"],a["k"],a["budget_policy"])].append(a)
    for key,rs in sorted(by.items()):
        valid=[q for q in rs if F(q["score"])>0]
        strict=[q for q in valid if q["strict_proved"]]
        summary.append(dict(group=key[0],h=key[1],k=key[2],budget_policy=key[3],cases=len(rs),positive=len(valid),
          median_score_all=round(statistics.median(float(F(q["score"])) for q in rs),8),
          median_score_feasible=None if not valid else round(statistics.median(float(F(q["score"])) for q in valid),8),
          median_equal_all=round(statistics.median(q["equal_split"] for q in rs),8),
          median_upper_all=round(statistics.median(q["product_upper"] for q in rs),8),
          provable_strict=len(strict),max_peak=max(q["peak"] for q in rs),max_operations=max(q["operations"] for q in rs)))
    fixed=[]
    for group in ("node","python","pip","certifi"):
        n,changing,_=groups[group];roster=[(m,1) for m in sorted(set(changing))]
        for h in (1,2,4,8,16,32):
            s=[roster]*h;a=solve(n,s,h,4);u,y,q=independent_certificate(n,s,4)
            x,z=a["cert"]
            fixed.append(dict(group=group,h=h,value=str(a["value"]),masks=a["masks"],primal=list(map(str,x)),dual=list(map(str,z)),
                 union_dual=list(map(str,y)),root_lower=str(q),upper=float(u),upper_exact=str(u),equal_split=independent_equal(n,s,4),raw_plans=len(roster)**h,operations=a["operations"]))
    print(json.dumps(dict(dataset={k:v[2] for k,v in groups.items()},price_tiers=prices,seed=631794,rows=rows,summary=summary,dense_checks=checks,fixed=fixed),indent=2))
if __name__=="__main__":main()
