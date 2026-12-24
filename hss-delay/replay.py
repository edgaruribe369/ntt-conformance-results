# SPDX-License-Identifier: MIT
"""Public release-date replay. All signing semantics and infrastructure are models."""
import csv
import json
from datetime import date
from pathlib import Path
from statistics import median
from planner import *
from temporal import solve

ROOT=Path(__file__).parent
START=date(2026,7,1)
DAYS=176

def load():
    raw=json.loads((ROOT/"data/releases.json").read_text())
    daily={}
    for name,records in raw.items():
        a=[0]*DAYS
        for record in records:
            if record["stable"]:
                for asset_date in record["asset_days"]:
                    i=(date.fromisoformat(asset_date)-START).days
                    if 0<=i<DAYS: a[i]+=1
        daily[name]=a
    assert sum(sum(a) for a in daily.values())==685
    return daily

def write_csv(name,rows):
    with (ROOT/name).open("w",newline="") as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

def flat(daily):
    daily=dict(daily); daily["pooled"]=[sum(z) for z in zip(*daily.values())]
    rows=[]
    for project,a in daily.items():
        for cut in (35,70,105,140):
            for scale in (1,4,16):
                e=sum(a[:cut])*scale; d=sum(a[cut:])*scale
                for h in (32,1024):
                    for n,f in ((3,1),(4,1),(4,2),(8,2)):
                        x,y,r=flat_delayed(n,f,h,e,d)
                        exact=sum(x)
                        separate=flat_immediate(n,f,h,d)+ceildiv(e,h)
                        immediate=flat_immediate(n,f,h,e+d)
                        assert exact<=separate
                        rows.append(dict(project=project,cut_days=cut,demand_scale=scale,leaf_capacity=h,
                                         components=n,failures=f,early=e,late=d,delayed=exact,
                                         separate=separate,immediate=immediate,saved=separate-exact))
    write_csv("flat-replay.csv",rows)
    print("Flat cases",len(rows),"saving vs separate",sum(r["saved"] for r in rows),
          "trees of",sum(r["separate"] for r in rows),
          "improved",sum(r["saved"]>0 for r in rows))
    print("Flat delayed roots > immediate",sum(r["delayed"]>r["immediate"] for r in rows),
          "equal",sum(r["delayed"]==r["immediate"] for r in rows),
          "less",sum(r["delayed"]<r["immediate"] for r in rows))
    active=[r for r in rows if r["separate"]]
    print("Flat savings median/max percent",round(median(100*r["saved"]/r["separate"] for r in active),3),
          round(max(100*r["saved"]/r["separate"] for r in active),3))

def temporal(daily):
    rows=[]; a=list(daily.values()); pooled=[sum(z) for z in zip(*a)]
    for f,g,replicas,site in [(1,0,2,[0,1,1,2,2,3,3,0]),(1,1,3,[0,1,2]*4)]:
        n=len(site); ids=list(range(n))
        for cut in (35,70,105,140):
            for h in (32,) if g else (32,1024):
                late=[sum(c[cut:]) for c in a]
                req=[(list(range(replica*replicas,(replica+1)*replicas)),d) for replica,d in enumerate(late)]
                req.append((ids,sum(late)))
                weeks=cut//7
                weekly=[sum(pooled[7*j:7*j+7]) for j in range(weeks)]
                jobs=[(ids,j,min(j+1,weeks-1),v) for j,v in enumerate(weekly) if v]
                rates=[[80]*weeks for _ in ids]
                caps=[ceildiv(sum(pooled),h)+1]*n
                d,dim=solve([0]*n,caps,h,site,jobs,rates,req,f,g,True,limit=90)
                assert d is not None
                # Direct scenario comparator kept for pure one-site loss.
                if g:
                    immediate=iv=ir=""
                else:
                    i,imdim=solve([0]*n,caps,h,site,jobs,rates,req,f,g,False,limit=90)
                    immediate=None if i is None else sum(i["x"]); iv,ir=imdim
                delayed=sum(d["x"])
                row=dict(f=f,g=g,modules=n,cut_days=cut,leaf_capacity=h,early=sum(weekly),
                         late=sum(late),delayed=delayed,delayed_variables=dim[0],
                         delayed_constraints=dim[1],immediate=immediate,
                         immediate_variables=iv,immediate_constraints=ir)
                rows.append(row)
                print("Scoped calendar",f,g,cut,h,"roots delayed/immediate",delayed,immediate,
                      "size",dim,flush=True)
    write_csv("calendar-replay.csv",rows)

if __name__=="__main__":
    daily=load()
    print("Asset count by repository:",{k:sum(v) for k,v in daily.items()})
    flat(daily); temporal(daily)
