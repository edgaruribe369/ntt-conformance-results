# SPDX-License-Identifier: MIT
"""Standard-library proof certificate verification for all fixed-roster points."""
from fractions import Fraction as F
import json
from pathlib import Path
source=json.loads(Path("data/release-membership.json").read_text())
replay=json.loads(Path("replay.json").read_text())
for z in replay["fixed"]:
    group=z["group"];h=z["h"]
    rows=[r for r in source["rows"] if r["source"]==group or group=="python" and r["source"] in ("certifi","pip")]
    states=sorted(set(int(r["mask"],16) for r in rows));n=len(states);full=(1<<n)-1
    roster={sum(int(row>>j&1)<<i for i,row in enumerate(states)) for j in range(len(source["fingerprints"]))}
    roster-={0,full}
    maximal=sorted(m for m in roster if not any(m!=k and m&k==m for k in roster))
    assert z["masks"]==maximal and z["raw_plans"]==len(roster)**h
    x,y=list(map(F,z["primal"])),list(map(F,z["dual"]))
    assert len(x)==len(maximal) and len(y)==n and all(v>=0 for v in x+y) and sum(x)==sum(y)
    assert all(sum(x[j] for j,m in enumerate(maximal) if m>>i&1)>=1 for i in range(n))
    assert all(sum(y[i] for i in range(n) if m>>i&1)<=1 for m in roster)
    assert F(z["value"])==4/(4+sum(x)-1)
    d=list(map(F,z["union_dual"]));q=F(z["root_lower"]);assert len(d)==n and min(d)>=0 and 4*q**h<=1
    assert all(sum(d[i] for i in range(n) if m>>i&1)<=1 for m in roster)
    v=max(d)+(sum(d)-max(d))*q
    assert F(z["upper_exact"])==(F(1) if v<=1 else v**(-h))
print("24 fixed-roster rational primal, dual, support and Holder certificates verified")
