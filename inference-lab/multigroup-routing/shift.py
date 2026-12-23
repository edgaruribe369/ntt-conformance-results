# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Numerical integration of the pair rule when reference rates shift."""
import argparse,json
from pathlib import Path
from itertools import product,combinations_with_replacement
from functools import lru_cache
from math import prod
import numpy as np
import pair

@lru_cache(None)
def matrix(same,k):
    labels=(0,0) if same else (0,1)
    return np.array([pair._row(labels,x,([r] if same else [r,s])+[1]*k)
       for x in pair.MASKS for r,s in product(range(3),repeat=2)],float)

def laws(p,q):
    g=len(p)
    def bank(t):return np.array([(1-t)**2,2*t*(1-t),t*t])
    out=[]
    for i,j in combinations_with_replacement(range(g),2):
        mix=np.ones(1)
        for a in range(g):
            if a!=i and a!=j:mix=np.convolve(mix,bank(q[a])[[2,1]])
        pm=[prod((p[h] if v else 1-p[h]) for h,v in zip((i,j),x)) for x in pair.MASKS]
        ref=np.outer(bank(q[i]),bank(q[j])).ravel()
        inputs=np.outer(pm,ref).ravel()
        law=np.array([1-mix.sum(),0.,0.,0.])
        for k,w in enumerate(mix):law+=w*(inputs@matrix(i==j,k))
        out.append(law)
        if i!=j:out.append(law[[0,2,1,3]])
    out=np.array(out)
    if out.shape!=(g*g,4) or np.any(out< -1e-12) or max(abs(out.sum(1)-1))>1e-12:
        raise ArithmeticError("law")
    return out

def tv(a,b):
    return float(np.max(np.sum(abs(a-b),axis=-1))/2)

def test(p,q):
    baseline=laws(q,q)
    fresh=laws(p,p)
    for a,b in [(baseline,q),(fresh,p)]:
        if tv(a,a[0])>1e-12 or abs(a[0]@[0,1,1,2]-pair.expected(b))>1e-12:
            raise ArithmeticError("equality")
    actual=laws(p,q)
    delta=float(max(abs(p-q)))
    d=tv(actual[:,None],actual[None,:])
    deviation=tv(actual,baseline[0])
    bound=1-(1-delta)**2
    if deviation>bound+1e-12 or d>2*deviation+1e-12:raise ArithmeticError("bounds")
    return {k:round(v,12) for k,v in dict(max_rate_difference=delta,
        radius_to_matched_reference=deviation,bound=bound,
        diameter=d,matched_diameter=tv(fresh[:,None],fresh[None,:])).items()}

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent.parent/'count-privacy'/'frequencies.json')
    d=json.loads(parser.parse_args().source.read_text())['by_seed_and_temperature']
    results={}
    def rates(tab):
        a=np.array(tab)
        return a[:,0]/a.sum(1)
    for temp in ('1','2'):
        for seed,x in d.items():
            results[temp+'-'+seed]=test(rates(x[temp]['test']),rates(x[temp]['validation']))
    print(json.dumps(dict(scope='Two slots, ten groups. Live rates from the test split, reference rates from validation. Numerical sums over 100 ordered patterns and four output masks per model. Fitted scenarios only.',results=results),indent=2))
