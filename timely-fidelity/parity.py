# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Order-free bounds on timely raw parity matches. No state estimation."""
import argparse
import json
from collections import defaultdict
from readout import archive, rows


def joined(z):
    def read(side):
        name, = [n for n in z.namelist() if n.endswith('fidelity_vs_rate_'+side+'_outcomes.json')]
        data = json.loads(z.read(name))
        if len(data['results'])!=25 or data['parameters']['num_repetitions']!=5:
            raise ValueError('outcome dimensions')
        return data['results']
    left, right = read('client'), read('server')
    used = set()
    entries = []
    for r in rows(z,'fidelity_vs_rate'):
        run, rep, fid = [int(r[k]) for k in ('run','rep','fid')]
        basis = r['basis']
        name = r['fid']+'-'+basis
        if (run,rep,name) in used:
            raise ValueError('duplicate measurement')
        used.add((run,rep,name))
        x,y = left[run][name][rep], right[run][name][rep]
        if x not in (0,1) or y not in (0,1) or basis[1]!=basis[3] or basis[1] not in 'XYZ':
            raise ValueError('outcome or basis')
        match = int((x ^ y ^ (basis[0]!=basis[2])) == (basis[1]=='Y'))
        entries.append((fid, basis, run, int(r['egp_ok'])-int(r['egp_create']), match))
    for source in (left,right):
        allkeys = {(k,i,label) for k, obj in enumerate(source)
                   for label,v in obj.items() for i in range(len(v))}
        if allkeys!=used:
            raise ValueError('incomplete mapping')
    return entries


def bounds(n,s,t):
    return max(0,s+t-n),min(s,t)


def plan(seq,width):
    """Minimum number of blocks controlling ambiguity at every sorted rank."""
    if type(width)!=int or width<0:
        raise ValueError('nonnegative integer width required')
    seq = sorted(seq,key=lambda pair:pair[0])  # stable, original order breaks ties
    intervals = []
    start = zeros = ones = 0
    for i,(_,v) in enumerate(seq):
        if v not in (0,1):
            raise ValueError('binary scores required')
        zeros += 1-v
        ones += v
        if min(zeros,ones)>width:
            intervals.append((start,i))
            start,zeros,ones=i,1-v,v
    if start<len(seq):
        intervals.append((start,len(seq)))
    return intervals


def analysis(data):
    out = []
    for f in range(50,81,5):
        subset=[r for r in data if r[0]==f]
        bybasis=defaultdict(list)
        byrun=defaultdict(list)
        for _,basis,run,t,x in subset:
            bybasis[basis].append((t,x))
            byrun[basis,run].append((t,x))
        if len(bybasis)!=12 or {len(v) for v in bybasis.values()}!={125}:
            raise ValueError('unexpected sweep')
        summary = dict(fid=f,n=len(subset),matches=sum(r[-1] for r in subset),deadlines=[])
        for limit in (50_000,100_000,200_000,500_000,1_000_000):
            row = dict(us=limit,timely=sum(r[3]<=limit for r in subset),
                       timely_matches=sum(r[-1] for r in subset if r[3]<=limit))
            for key,groups in [('basis',bybasis),('basis_run',byrun)]:
                lo = hi = 0
                for g in groups.values():
                    left,right=bounds(len(g),sum(x for t,x in g),sum(t<=limit for t,x in g))
                    lo += left
                    hi += right
                row[key]=[lo,hi]
                if not lo<=row['timely_matches']<=hi:
                    raise ArithmeticError('wrong bound')
            summary['deadlines'].append(row)
        summary['extra_counts']={w:sum(len(plan(v,w))-1 for v in bybasis.values())
                                 for w in (0,1,2,5,10)}
        out.append(summary)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path')
    p.add_argument('--download',action='store_true')
    args=p.parse_args()
    with archive(args.path,args.download) as z:
        print(json.dumps(analysis(joined(z)),indent=2))
