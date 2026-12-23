# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Minimum-cost common reporting mask for a small number of profiles."""
from itertools import product
from demand_bounds import demand_summary, reserve


def solve(options, limits, prices):
    if (len(prices)!=len(options) or any(x<0 for x in prices)
        or any(len(row)!=len(limits) for row in options)):
        raise ValueError('invalid costs or number of profiles')
    if any(x<0 for x in limits):
        return None
    states = {(0,)*len(limits):(0,0)}
    for i,row in enumerate(options):
        new = {}
        for g,(cost,mask) in states.items():
            for mode in (0,1):
                y = []
                for suffix,pair,H in zip(g,row,limits):
                    z,p,s,m = pair[mode]
                    if max(m,suffix+p)>H:
                        break
                    y.append(max(s,suffix+z))
                else:
                    score = cost+mode*prices[i], mask | mode<<i
                    y=tuple(y)
                    if y not in new or score<new[y]:
                        new[y]=score
        states = new
    return min(states.values(),default=None)


def reports(series,width,loads):
    demands = [sum(series)*p//(100*len(series)) for p in loads]
    return [tuple(tuple(demand_summary(block,d*len(block),d,coarse)
                        for coarse in (True,False)) for d in demands)
            for block in [series[i:i+width] for i in range(0,len(series),width)]]


def evaluate(matrix,mask):
    return [reserve(options[(mask>>i)&1] for i,options in enumerate(profile))
            for profile in zip(*matrix)]


def verify():
    checked=0
    for sample in product((0,3,6),repeat=6):
        matrix = reports(sample,2,[65,95,110])
        costs = [2,1,3]
        all_masks = [(sum(c for i,c in enumerate(costs) if (mask>>i)&1),mask,
                     evaluate(matrix,mask)) for mask in range(8)]
        ordered = all_masks[-1][2]
        for limits in (ordered,[v-1 for v in ordered],[v+1 for v in ordered],
                       [ordered[0]+3,ordered[1],ordered[2]+1]):
            expected = min(((c,m) for c,m,vals in all_masks
                       if all(v<=lim for v,lim in zip(vals,limits))),default=None)
            if solve(matrix,limits,costs)!=expected:
                raise ValueError((sample,limits,expected))
            checked+=1
    return checked


if __name__=='__main__':
    from argparse import ArgumentParser
    from pathlib import Path
    from csv import DictReader
    from hashlib import sha256
    from io import StringIO
    import json
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--csv',type=Path,required=True)
    raw=parser.parse_args().csv.read_bytes().replace(b'\r\n',b'\n')
    if sha256(raw).hexdigest() != 'f512eab1d7cac384c03cb29492061f2c40a942d8f1c7151299c07ea60a7b7b84':
        raise ValueError('expected Horgan et al. v2 baseline CSV')
    series = {9:[],12:[],15:[]}
    for row in DictReader(StringIO(raw.decode('ascii'))):
        series[int(float(row['VOA_dB']))].append(int(row['SecureKeyRate_bps'])//256)
    loads = [90,95,99]
    rows = []
    for setting,source in series.items():
        for width in [5,7,15,21,35,105]:
            matrix = reports(source,width,loads)
            costs=[1]*len(matrix)
            for pct in [100,110]:
                limits=[x*pct//100 for x in evaluate(matrix,(1<<len(matrix))-1)]
                union=0
                minima=[]
                for i,limit in enumerate(limits):
                    cost,mask=solve([(row[i],) for row in matrix],[limit],costs)
                    union|=mask
                    minima.append(cost)
                optimum, chosen=solve(matrix,limits,costs)
                if (optimum!=chosen.bit_count() or optimum>union.bit_count()
                    or any(x>y for x,y in zip(evaluate(matrix,chosen),limits))):
                    raise ArithmeticError('infeasible assignment')
                rows.append([setting,width,pct,minima,union.bit_count(),optimum])
    print(json.dumps(dict(small_cases=verify(),loads=loads,
           columns=['dB','width','reserve_pct','individual_minima','deterministic_union','joint_minimum'],
           rows=rows),indent=2))
