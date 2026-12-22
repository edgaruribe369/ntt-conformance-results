# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Secondary analysis of pinned adapter measurements. No inference or downloads."""
from pathlib import Path
from hashlib import sha256
import argparse
import json
from math import fsum, isfinite
from release_gate import histogram, assess, check

ROOT = Path(__file__).resolve().parent
PIN = "e53bcd42782d0595d01eac2cd629a3789c4d347e"
CUTS = (980000,985000,990000,995000,1000000)
ARMS = ("row","column","fp16","random")


def read_inputs(root):
    hashes = json.loads((ROOT/"published-sha256.json").read_bytes())
    keep = {}
    for path, digest in hashes.items():
        data = (root/path).read_bytes()
        check(sha256(data).hexdigest()==digest)
        if path.endswith(".json"):
            keep[path] = json.loads(data)
    return keep


def profile(rows, n, count):
    check(len(rows)==count and all(len(row)==4 and all(map(isfinite,row)) and
                                    0 <= row[3] <= n and int(row[3])==row[3] for row in rows))
    p = histogram([n]*count, [int(row[3]) for row in rows])
    return dict(**p, kl=fsum(row[2] for row in rows)/(n*count),
                negative_kl_records=sum(row[2]<0 for row in rows))


def metric(p,t):
    summary = assess({k:p[k] for k in ("bins","classes","mismatches","examples","trials")}, t)
    return summary["examples_below_target"], int(summary["decision"]=="MEETS")


def compare(baseline,other):
    check(baseline["examples"]==other["examples"])
    cutoffs = sorted({v+1 for p in (baseline,other) for v,_ in p["bins"] if v<1_000_000})
    diff = [metric(other,t)[0]-metric(baseline,t)[0] for t in cutoffs]
    return ("cross" if any(x<0 for x in diff) and any(x>0 for x in diff) else
            "fewer" if any(x<0 for x in diff) else "more" if any(x>0 for x in diff) else "tie")


def summarize(rows):
    arms = {}
    for name in ARMS:
        # Average the three random seed counts after thresholding, never before.
        def total(fn):
            return fsum(fsum(fn(p) for p in r["profiles"][name])/len(r["profiles"][name])
                        for r in rows)
        arms[name] = dict(mismatches=total(lambda p:p["mismatches"]),
                          below={str(t):total(lambda p:metric(p,t)[0]) for t in CUTS},
                          pooled_passes=total(lambda p:metric(p,990000)[1]),
                          every_passes=total(lambda p:metric(p,990000)[0]==0))
    comparisons = {}
    for name in ("column","fp16"):
        pairs = [(r["profiles"]["row"][0],r["profiles"][name][0]) for r in rows]
        delta = [metric(b,990000)[0]-metric(a,990000)[0] for a,b in pairs]
        order = [compare(a,b) for a,b in pairs]
        comparisons[name+"_vs_row"] = dict(wins=sum(x<0 for x in delta),
            losses=sum(x>0 for x in delta),ties=delta.count(0),
            across_all_cutoffs={k:order.count(k) for k in ("fewer","more","cross","tie")})
    return dict(pairs=len(rows),arms=arms,**comparisons)


def study(root):
    data = read_inputs(root)
    more = set(json.loads((ROOT/"additional.json").read_bytes()))
    plan = data["exam/adapters.json"]
    groups = {tuple(pair):g for g in ("gentle","strong") for pair in plan[g]}
    small = []
    for path, rec in data.items():
        if not path.startswith("exam/results/"):
            continue
        key = rec["base"],rec["adapter"]
        check(rec["positions"]==192 and key in groups)
        table = rec["texts"]
        names = (["bf16 nearest"],["bf16 loud"],["fp16 nearest"],
                 ["bf16 random","bf16 random 2","bf16 random 3"])
        p = {k:[profile(table[arm],192,96) for arm in methods] for k,methods in zip(ARMS,names)}
        small.append(dict(base=key[0],adapter=key[1],group=groups[key],
                          cohort="new" if path in more else "first",profiles=p))
    check(len(small)==18 and set(groups)=={(r["base"],r["adapter"]) for r in small})
    check(sum(r["cohort"]=="new" for r in small)==len(more)==5)
    q = data["exam/qwen4/results.json"]
    labels = data["exam/qwen4/adapters.json"]
    check(q["positions"]==240 and not q["smoke"] and q["names"]==labels["use"]
          and len(set(q["names"]))==len(q["names"])==5)
    large = []
    for name in q["names"]:
        p = {k:[profile(q["texts"][name+"|"+arm],240,52)]
             for k,arm in zip(ARMS,("usual","loud","fp16","coin"))}
        large.append(dict(base="Qwen4-35B-A3B",adapter=name,
                          group="gentle" if name in labels["gentle"] else "strong",profiles=p))
    groups = {k:summarize([r for r in small if r[field]==k])
              for field in ("cohort","group","base") for k in sorted({r[field] for r in small})}
    groups.update(small=summarize(small),qwen4=summarize(large))
    return dict(revision=PIN,groups=groups,small=small,qwen4=large)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("checkout",type=Path)
    print(json.dumps(study(ap.parse_args().checkout),indent=2,allow_nan=False))
