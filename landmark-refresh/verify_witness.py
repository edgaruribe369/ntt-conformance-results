# SPDX-License-Identifier: MIT
"""Independent audit of the concrete constant-capacity workload witness.

No refresh optimizer imported; scan all interval inequalities. Also audit
both named replay count traces in the witness directly from the input calendar.
"""
import json
from pathlib import Path
from itertools import accumulate
from math import comb
HERE=Path(__file__).resolve().parent

def independent():
    w=json.loads((HERE/'witness.json').read_text());row=w['row'];hist=w['release_histogram'];cap=w['capacities'];T=len(cap);f=row['outage_budget'];lag=row['lag_h'];life=row['expiry_h'];M=w['memory']
    assert len(set(cap))==1;B=cap[0]
    assert T==len(hist)+lag==row['ticks'];assert sum(hist)==row['records']
    c=[0]+list(accumulate(hist));N=len(hist)
    def pref(t):return c[min(N,max(0,t+1))]
    R=[pref(t) for t in range(T)];D=[pref(t-lag) for t in range(T)];E=[pref(t-life-1) for t in range(T)]
    bound=0;cases=0
    for a in range(-1,T):
        for b in range(max(0,a),T):
            cases+=1
            available=B*max(0,b-a-f)
            if a<0:assert D[b]<=available
            else:
                assert D[b]<=R[a]+available
                bound=max(bound,D[b]-E[a]-available)
    assert M==bound
    key=w['witness'];a=key['a'];b=key['b'];lost=key['lost_ticks'];assert len(set(lost))==len(lost)<=f and all(a<t<=b for t in lost)
    supply=sum(cap[t] for t in range(a+1,b+1) if t not in lost)
    assert D[b]-E[a]-supply==M and D[b]>min(R[a],M-1+E[a])+supply
    for k,fs in [('no_outage_residents',[]),('witness_outage_residents',lost)]:
        sizes=w[k];assert len(sizes)==T;assert max(sizes)<=M
        previous=0
        for t,z in enumerate(sizes):
            x=z+E[t];assert D[t]<=x<=R[t]
            assert 0<=x-previous<=(0 if t in fs else cap[t]);previous=x
        assert previous==sum(hist)
    assert max(w['no_outage_residents'])==M
    print('independent interval pairs',cases,'exact optimum',M,'eager',row['eager_peak'])
    print('lower witness',key,'D[b]',D[b],'retired by a',E[a],'surviving capacity',supply)
    print('both cumulative trace audits passed; scenario count',sum(comb(T,k) for k in range(f+1)))

if __name__=='__main__':independent()
