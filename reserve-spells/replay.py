"""Retrospective sizing from Weiss's normalized railway rate files."""
# SPDX-License-Identifier: MIT
from decimal import Decimal
from datetime import datetime
from hashlib import sha256
from pathlib import Path
from archive_plan import solve,worst
import json
import sys

S = 950
CAP = 1200000
FILES = {"COW":"88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac",
         "T12":"d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8"}


def load(folder,name,level,width=300,offset=0):
    data = (Path(folder)/("data_"+name+".txt")).read_bytes()
    if sha256(data).hexdigest()!=FILES[name]:
        raise ValueError("wrong source")
    rows = [line.split() for line in data.decode("ascii").splitlines()]
    t = [int(datetime.fromisoformat(stamp).timestamp()) for stamp,_ in rows]
    H = S*(t[-1]-t[0])
    stock = CAP
    out = []
    for i,(_,rate) in enumerate(rows):
        if i:
            assert t[i]>t[i-1]
            stock = max(0,min(CAP,stock+(t[i]-t[i-1])*(supply-S)))
        supply = int(Decimal(rate)*1000)
        assert 0<=supply<=2*S
        x = (t[i]-t[0])*S
        margin = stock-level
        if margin>=0:
            out.append((max(0,x-margin),min(H,x+margin),(t[i]-offset)//width))
    return H,out


def calendar(v,phase):
    return [(l,r,(t-phase)//300) for l,r,t in v]


def pick(v,ids):
    return [v[i] for i in ids]


def study(folder,route,level):
    import drifting
    H,v = load(folder,route,level,1)
    fixed = calendar(v,0)
    D0 = worst(fixed,H,1,1)
    D = drifting.worst(v,H,300,1)
    assert D0<=D
    ids = solve(fixed,H,D0,1,1)
    fixed_ids = solve(fixed,H,D,1,1)
    movable = drifting.solve(v,H,D,300,1)
    as_two = solve(fixed,H,D,0,2)
    assert worst(pick(fixed,ids),H,1,1)==D0
    assert worst(pick(fixed,fixed_ids),H,1,1)<=D
    assert drifting.worst(pick(v,movable),H,300,1)==D
    assert worst(pick(fixed,as_two),H,0,2)<=D
    assert len(as_two)<=len(fixed_ids)<=len(movable)
    result = dict(route=route,level=level,eligible=len(v),indices=ids,
        utc_at_common=fixed_ids,unknown=movable,isolated=as_two,
        no_loss=worst(fixed,H,0,0),two_loss=worst(fixed,H,0,2),utc=D0,
        any_phase=D,utc_plan_worst=drifting.worst(pick(v,fixed_ids),H,300,1),
        isolated_plan_worst=drifting.worst(pick(v,as_two),H,300,1))
    print(route,level,len(ids),len(as_two),len(fixed_ids),len(movable),
          D0,D,result['utc_plan_worst'],result['isolated_plan_worst'],file=sys.stderr)
    return result


if __name__=="__main__":
    print(json.dumps([study(sys.argv[1],n,l) for n in FILES for l in
                      (120000,600000,960000)],separators=(',',':')))
