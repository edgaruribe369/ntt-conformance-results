# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Compare the single-target tolerance with the all-corner tolerance."""
import json
import sys
from pathlib import Path
from guard_single import f, single
from test_field_secondary import load, check, planner


def study(inputs, reports):
    output=[]
    for row in json.loads((reports/'guards.json').read_text())['rows']:
        label,hold,p,b,volume=row[:5]
        clock,rate=load(inputs,label)
        dt=[y-x for x,y in zip(clock,clock[1:])]
        rates=rate[:-1] if hold=='earlier' else rate[1:]
        jobs=[(d*v,950000000*d,p*9500000*d) for d,v in zip(dt,rates)]
        margins=single(jobs,b)
        r=f.capacity(jobs)[1][1:]
        net=[d-s for s,d,u in jobs]
        limit=[u for s,d,u in jobs]
        check(sum(planner(b,net,limit,r))==volume,row)
        for flag in (0,1):
            m,j=min(((m,i) for i,m in enumerate(margins)
                     if m is not None and (not flag or r[i])),default=(None,None))
            if m is not None:
                check(row[7+flag] is not None and row[7+flag]<=m,row)
                for delta in (0,1):
                    t=r[:]
                    t[j]+=m+delta
                    extra=sum(planner(b,net,limit,t))-volume
                    check((extra==0)==(delta==0),row)
            output.append([label,hold,p,'positive' if flag else 'all',
                           row[7+flag],m,None if j is None else j+1])
    return dict(unit='1e-9 normalized rate-seconds, null for unbounded tolerance',
                columns=['series','hold','eligible_percent','selection','box_tolerance',
                         'single_tolerance','one_limiting_slot_1based'],rows=output)


if __name__=='__main__':
    root=Path(__file__).resolve().parent
    if len(sys.argv)>2:
        root=Path(sys.argv[2])
    print(json.dumps(study(Path(sys.argv[1]),root),indent=1))
