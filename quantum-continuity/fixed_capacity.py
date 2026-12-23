# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Repeat the policy comparison at the same capacity across all three eligibility ceilings."""
import json
from argparse import ArgumentParser
from pathlib import Path
from continuity import TRACES,data,requirements,plan
from lookahead import minimum,preview


def fixed(name,points):
    times=[int((stamp-points[0][0]).total_seconds()) for stamp,_ in points]
    dt=[b-a for a,b in zip(times,times[1:])]
    rows=[]
    for hold,readings in [('left',points[:-1]),('right',points[1:])]:
        def jobs(pct):
            return [(t*r,95*10**7*t,pct*95*10**5*t) for t,(_,r) in zip(dt,readings)]
        capacity=(max(requirements(jobs(1)))+max(requirements(jobs(0))))//2
        for pct in (1,5,10):
            seq=jobs(pct)
            horizon=minimum(seq,times[1:],capacity)
            cost=plan(seq,capacity)[0]
            if preview(seq,times[1:],capacity,horizon)!=cost:
                raise ArithmeticError('feasible horizon')
            if horizon>0 and preview(seq,times[1:],capacity,horizon-1) is not None:
                raise ArithmeticError('minimum horizon')
            rows.append([name,hold,pct,capacity,horizon,cost])
    return rows


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    folder=p.parse_args().folder
    rows=[]
    for name in TRACES:
        rows.extend(fixed(name,data(name,(folder/('data_'+name+'.txt')).read_bytes())))
    print(json.dumps(dict(source='https://doi.org/10.5281/zenodo.15873852',
          note='Normalized 0.95 modeled demand, volume and storage in billionths of one normalized rate-second',
          columns=['series','rate_hold','eligible_pct','fixed_capacity','minimum_preview_s','alternative_volume'],
          rows=rows),indent=1))
