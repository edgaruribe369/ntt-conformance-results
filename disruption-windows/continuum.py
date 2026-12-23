# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent continuous-time rail study. Input raw rate directory and rail JSON."""
from datetime import datetime
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

HASHES = {'COW':'88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac',
          'T12':'d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8'}

D = 950000000
L = 600
P = D*L


def assess(directory, record):
    scheme,hold = record['label'].split('-')
    data = (Path(directory)/('data_'+scheme+'.txt')).read_bytes()
    if sha256(data).hexdigest()!=HASHES[scheme]:
        raise ValueError('data digest')
    pairs = [line.split() for line in data.decode('ascii').splitlines()]
    t = np.array([int(datetime.fromisoformat(a).timestamp()) for a,b in pairs])
    t -= t[0]
    s = np.array([int(Decimal(b)*10**9) for a,b in pairs])
    z = D-(s[:-1] if hold=='earlier' else s[1:])
    if np.min(z+D)<0 or np.min(np.diff(t))<=0:
        raise ValueError('proof requires monotone depletion in each event')
    q = np.r_[0,(z*np.diff(t)).cumsum()]
    pre = np.minimum.accumulate(q)
    suf = np.maximum.accumulate(q[::-1])[::-1]
    nominal = int(max(q-pre))
    if nominal!=record['nominal']:
        raise AssertionError('nominal')
    def prefix(a):
        i = np.searchsorted(t,a,side='right')-1
        return np.minimum(pre[i],q[i]+(a-t[i])*z[i])
    def suffix(a):
        i = np.searchsorted(t,a,side='left')
        return np.maximum(suf[i],q[i]-(t[i]-a)*z[i-1])
    def evaluate(witness,row):
        y = t[witness]
        k = row['k']
        if (y[-1]+L>t[-1] or np.any(np.diff(y)<row['gap']) or
                np.any(y[k:]-y[:-k]<row['width'])):
            raise AssertionError('witness conditions')
        # Exact charge at each raw clock and each event boundary.
        x = np.union1d(t,np.r_[y,y+L])
        i = np.searchsorted(t,x)
        j = np.searchsorted(y,x)
        extra = j*L - np.where(j==0,0,np.maximum(0,y[j-1]+L-x))
        balance = q[i]-(t[i]-x)*z[i-1]+D*extra
        if int(max(balance-np.minimum.accumulate(balance)))!=row['joint']:
            raise AssertionError('witness score')
    cache = {}
    def component(span):
        if span not in cache:
            x = t[:np.searchsorted(t,t[-1]-span,side='right')]
            y = t[np.searchsorted(t,span):]
            corner_left = suffix(x+span)-pre[:len(x)]
            corner_right = suf[-len(y):]-prefix(y-span)
            cache[span] = int(max(corner_left.max(),corner_right.max()))
        return cache[span]
    single = max(nominal,component(L)+P)
    if single<record['single']:
        raise AssertionError('single')
    rows = []
    for row in record['rows']:
        evaluate(row['witness'],row)
        g,k,w = row['gap'],row['k'],row['width']
        if not (L<=g and k*g<w):
            raise ValueError('expected detuning')
        joint = pair = single
        rank = 1
        while True:
            c,r = divmod(rank,k)
            a,b = L+c*w+r*g,L+max(rank*g,c*w+r*L)
            if b>t[-1]:
                break
            if a<=t[-1]:
                joint = max(joint,component(a)+P*(rank+1))
            pair = max(pair,component(b)+P*(rank+1))
            rank+=1
        if joint<row['joint'] or pair<row['separate'] or pair<joint:
            raise AssertionError('continuity')
        rows.append(dict(gap=g,k=k,width=w,joint=joint,separate=pair))
    fixed = (2100 if scheme=='COW' else 1100)*10**9
    def counts(A):
        return [sum(x['joint']<=fixed for x in A),sum(x['joint']<=fixed<x['separate'] for x in A)]
    return dict(label=record['label'],observations=len(t),duration=int(t[-1]),
                max_supply=int(s.max()),nominal=nominal,single=single,
                fixed=fixed,grid=counts(record['rows']),continuous=counts(rows),
                grid_to_fail=sum(x['joint']<=fixed<y['joint'] for x,y in zip(record['rows'],rows)),
                rows=rows)


if __name__=='__main__':
    print(json.dumps([assess(sys.argv[1],record) for record in json.loads(Path(sys.argv[2]).read_text())
                      if record['label'].startswith(('COW-','T12-'))]))
