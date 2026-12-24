# SPDX-License-Identifier: MIT
"""Replay factual public release counts under explicitly modeled contracts."""
from itertools import product
from pathlib import Path
import csv
import json
from statistics import median
from math import comb
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix
from reserve import (mixed_closed, mixed_capacity, ceildiv, site_tau, site_reserve,
                     site_capacity, replicated_reserve, grouped, check_reserve)
from compact import solve_compact, compact_model
from test import outage_survivors

HERE = Path(__file__).resolve().parent


def retrieve():
    data = json.loads((HERE / "data/releases.json").read_text())
    stable = {k: sorted((x for x in v if x["stable"]), key=lambda x: x["date"])
              for k, v in data.items()}
    return stable


def split(rows):
    k = len(rows) // 2
    return sum(x["n"] for x in rows[:k]), sum(x["n"] for x in rows[k:])


def residual(n, h, old_jobs):
    """Assume one initial subtree per location; consume jobs round robin."""
    remaining = [h] * n
    for i in range(old_jobs):
        j = i % n
        if remaining[j] == 0:
            remaining[j] = h
        remaining[j] -= 1
    return remaining


def report_file(name, rows):
    if not rows:
        raise ValueError("empty table")
    with (HERE / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def symmetric(data):
    counts = {k: sum(x["n"] for x in v) for k, v in data.items()}
    counts["pooled illustration"] = sum(counts.values())
    rows = []
    for (repo, source_jobs), (s, m), (f, g), h, multiplier in product(
        counts.items(), [(3,2),(4,4),(6,8),(8,8)], [(1,0),(1,1),(2,1),(2,2)], (32,1024), (1,8,64)
    ):
        n = s*m
        fcard = f*m + g
        if fcard >= n:
            continue
        jobs = source_jobs * multiplier
        r = ceildiv(jobs,h)
        x = mixed_closed(s,m,f,g,r)
        optimal = sum(map(sum,x))
        assert h*mixed_capacity(x,f,g) >= jobs
        cardinality = site_tau(n,fcard,r)
        assert cardinality >= optimal
        rows.append(dict(repo=repo,source_jobs=source_jobs,jobs=jobs,multiplier=multiplier,sites=s,modules_per_site=m,
                         lost_sites=f,lost_other_modules=g,height_quantum=h,
                         required_subtree_units=r,new_roots=optimal,
                         arbitrary_fm_plus_g=cardinality,
                         saved_fraction=1-optimal/cardinality))
    report_file("symmetric.csv", rows)
    print("symmetric replay cases",len(rows),"strict savings",
          sum(r["new_roots"] < r["arbitrary_fm_plus_g"] for r in rows),
          "median savings",f'{median(r["saved_fraction"] for r in rows):.6f}',
          "max", f'{max(r["saved_fraction"] for r in rows):.6f}')
    for r in rows:
        if r["repo"] == "pooled illustration" and (r["sites"],r["modules_per_site"],r["lost_sites"],r["lost_other_modules"],r["height_quantum"],r["multiplier"])==(6,8,1,1,32,1):
            print("pooled headline", r)
    return counts


def replica(counts):
    tree = (counts["curl/curl"], [
        (counts["openssl/openssl"],[(counts[r],[]) for r in (
            "zephyrproject-rtos/zephyr","FreeRTOS/FreeRTOS","espressif/esp-idf")]),
        (0,[(counts[r],[]) for r in ("tianocore/edk2","raspberrypi/firmware")])])
    def scale(v,k):
        d,ch=v
        return (d*k,[scale(c,k) for c in ch])
    def local(v):
        d,ch=v
        return [d]+[d2 for c in ch for d2 in local(c)]
    rows = []
    for s, f, h, multiplier in product((3,4,6,8),(1,2),(32,1024),(1,2,8,64)):
        scope = scale(tree,multiplier)
        r, req = replicated_reserve(scope,s,f,h)
        opt = sum(map(sum,r))
        for ids,d in req:
            totals = [h*sum(r[i][j] for i in ids) for j in range(s)]
            assert mixed_capacity([[v] for v in totals],f,0)>=d
        separate = sum(site_tau(s,f,ceildiv(d,h)) for d in local(scope))
        lower = site_tau(s,f,ceildiv(req[-1][1],h))
        assert lower <= opt <= separate
        rows.append(dict(sites=s,lost_sites=f,height_quantum=h,multiplier=multiplier,
                         jobs=req[-1][1],optimal=opt,dedicated_classes=separate,
                         scope_free_lower=lower,saved_fraction=1-opt/separate))
    report_file("replicated.csv",rows)
    print("replicated cases",len(rows),"strict savings",
          sum(r["optimal"] < r["dedicated_classes"] for r in rows),
          "median savings",f'{median(r["saved_fraction"] for r in rows):.6f}')
    print("replicated headline",next(r for r in rows if (r["sites"],r["lost_sites"],r["height_quantum"],r["multiplier"])==(4,1,32,1)))


def try_site(initial, caps, h, f, d):
    try:
        x = site_reserve(initial,caps,h,f,d)
    except ValueError:
        return None
    assert site_capacity(initial,x,h,f)>=d
    return sum(x)


def partial(data):
    periods = {k: split(v) for k,v in data.items()}
    periods["pooled illustration"] = tuple(sum(v[j] for v in periods.values()) for j in range(2))
    rows = []
    for (repo,(old,new)), s,f,h,k in product(periods.items(),(3,4,6),(1,2),(32,1024),(1,2,4,16,64)):
        if not new:
            continue
        b = residual(s,h,old)
        d = new*k
        u = max(2,ceildiv(d,h*(s-f))+1)
        caps = [u+(j%3)-1 for j in range(s)]
        opt = try_site(b,caps,h,f,d)
        zero = try_site([0]*s,caps,h,f,d)
        rounded = try_site([v//h*h for v in b],caps,h,f,d)
        assert opt is not None or (zero is None and rounded is None)
        if rounded is not None:
            assert opt <= rounded
        if zero is not None:
            assert opt <= zero
        rows.append(dict(repo=repo,old_jobs=old,new_jobs=d,multiplier=k,sites=s,lost_sites=f,
                         height_quantum=h,residual=" ".join(map(str,b)),caps=" ".join(map(str,caps)),
                         optimal=opt,whole_tree_credit=rounded,zero_credit=zero))
    report_file("partial.csv",rows)
    common = [r for r in rows if r["optimal"] is not None and r["zero_credit"] not in (None,0)]
    reductions = [1-r["optimal"]/r["zero_credit"] for r in common]
    common_round = [r for r in rows if r["optimal"] is not None and r["whole_tree_credit"] not in (None,0)]
    print("partial cases",len(rows),"zero-credit comparable",len(common),"strict",
          sum(v>0 for v in reductions),"median saved",f'{median(reductions):.6f}')
    print("partial vs whole-tree-credit comparable",len(common_round),"strict",
          sum(r["optimal"]<r["whole_tree_credit"] for r in common_round),
          "median saved",f'{median(1-r["optimal"]/r["whole_tree_credit"] for r in common_round):.6f}')


def explicit_reference(initial,caps,h,sites,reqs,f,g):
    rr,cc,dd,lb = [],[],[],[]
    for inds,demand in reqs:
        for surv in outage_survivors([sites[i] for i in inds],f,g):
            ix=[inds[j] for j in surv]
            row=len(lb)
            for i in ix:
                rr.append(row)
                cc.append(i)
                dd.append(h)
            lb.append(demand-sum(initial[i] for i in ix))
    m=coo_matrix((dd,(rr,cc)),shape=(len(lb),len(initial))).tocsc()
    result=milp(np.ones(len(initial)), integrality=np.ones(len(initial)),
                bounds=Bounds(0.,caps), constraints=LinearConstraint(m,lb,np.inf),
                options={"mip_rel_gap":0., "time_limit":20.})
    if result.status!=0 or getattr(result,"mip_gap",0)>1e-7:
        raise RuntimeError(result.message)
    x=[int(round(v)) for v in result.x]
    assert all(0<=a<=u for a,u in zip(x,caps))
    assert check_reserve(initial,x,h,sites,reqs,f,g)
    return x,len(lb)


def heterogeneous(counts):
    groupa=sum(counts[r] for r in ("zephyrproject-rtos/zephyr","FreeRTOS/FreeRTOS",
                                    "espressif/esp-idf","openssl/openssl"))
    groupb=counts["tianocore/edk2"]+counts["raspberrypi/firmware"]
    total=groupa+groupb+counts["curl/curl"]
    rows=[]
    # Every site has a module in each scope, with unequal numbers of extra
    # modules; these are assumed policy domains, not the repositories' architecture.
    sites = [0,0,1,1,1,2,2,3,3,3]
    a = [0,2,3,5,7]
    b = [1,4,6,8,9]
    reqs=[(a,groupa),(b,groupb),(list(range(len(sites))),total)]
    for h, old, f, g in [(32,0,1,1),(32,200,1,1),(32,350,1,2),
                         (1024,200,1,1)]:
        initial = residual(len(sites),h,old) if old else [0]*len(sites)
        caps=[4+(i%3) for i in range(len(sites))]
        x,res,size=solve_compact(initial,caps,h,sites,reqs,f,g,time_limit=30)
        assert x is not None
        y,explicit_rows=explicit_reference(initial,caps,h,sites,reqs,f,g)
        assert sum(x)==sum(y)
        rows.append(dict(height_quantum=h,synthetic_past_jobs=old,lost_sites=f,
                         lost_other_modules=g,required_jobs=total,new_roots=sum(x),
                         allocation=" ".join(map(str,x)),compact_vars=size[0],
                         compact_rows=size[1],explicit_rows=explicit_rows))
    report_file("heterogeneous.csv",rows)
    print("heterogeneous replay cases",len(rows),"compact MILP and explicit optimum agree")
    for row in rows: print(row)
    s,m,f,g=12,8,2,4
    n=s*m
    x=mixed_closed(s,m,f,g,ceildiv(total,32))
    assert 32*mixed_capacity(x,f,g)>=total
    mdl=compact_model([0]*n,[5]*n,32,[i//m for i in range(n)],[(list(range(n)),total)],f,g)
    print("large modeled geometry: sites, modules, f, g",s,m,f,g,
          "compact vars",len(mdl.upper),"rows",len(mdl.rows),
          "explicit maximal scenarios",comb(s,f)*comb((s-f)*m,g),
          "closed optimum",sum(map(sum,x)))


if __name__=="__main__":
    stable=retrieve()
    print("retained stable nonzero releases",sum(x["n"]>0 for v in stable.values() for x in v))
    print("asset counts",{k:sum(x["n"] for x in v) for k,v in stable.items()})
    counts=symmetric(stable)
    replica(counts)
    partial(stable)
    heterogeneous(counts)
