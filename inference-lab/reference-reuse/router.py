# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""All unordered two-family scenarios in the earlier count tables."""
import json,itertools
from pathlib import Path
import numpy as np
from overlap import kernel,moments
from functools import lru_cache

@lru_cache(None)
def rule(n,design):
    return np.array(kernel(n,design),float)

def summarize(pairs,n):
    out={}
    for name in ('product','rank','shift'):
        rows=[moments(rule(n,name),p,q) for p,q in pairs]
        out[name]={k:round(float(np.mean([z[k] for z in rows])),12) for k in rows[0]}
        if name=='rank':ref=rows
        if name=='shift':
            def change(k):
                z=np.array([a[k]-b[k] for a,b in zip(rows,ref)])
                return dict(positive=int(sum(z>1e-14)),negative=int(sum(z< -1e-14)),
                            minimum=round(float(z.min()),14),maximum=round(float(z.max()),14))
            out['change']={k:change(k) for k in ('low','diameter','delta')}
        if name=='product' and any(abs(r['delta']-r['floor'])>1e-12 for r in rows):
            raise ArithmeticError('product')
    return out

def joint(pairs):
    def score(p,q):
        gain=p*q*(1-p)*(1-q)*(4-p-q+.75*p*q)
        return [10-9*p*q,10-9*p*q-3*gain,3*gain]
    v=np.array([score(p,q) for p,q in pairs])
    before,after,saved=v.mean(axis=0)
    return {k:round(float(x),12) for k,x in dict(
        distinct=before,triple=after,percent=100*saved/before,
        min_saved=v[:,2].min(),max_saved=v[:,2].max()).items()}

def main():
    source=Path(__file__).resolve().parent.parent/'count-privacy'/'frequencies.json'
    d=json.loads(source.read_text())['by_seed_and_temperature']
    results={}
    for t in ('1','2'):
        tabs={s:np.array(x[t]['test']) for s,x in d.items()}
        tabs['pooled']=sum(tabs.values())
        for label,tab in tabs.items():
            rates=tab[:,0]/tab.sum(1)
            if len(rates)!=10 or not all((rates>0)&(rates<=1)):raise ValueError('support')
            pairs=list(itertools.combinations(rates,2))
            results[t+'-'+label]={'range':[float(min(rates)),float(max(rates))],
                                  'pairs':len(pairs),'joint':joint(pairs),'buffers':{n:summarize(pairs,n) for n in (3,7,15,31,63)}}
    return dict(scope='Each scenario has two predicted families. Mean of exact-law numerical calculations over all 45 pairs. Fitted test probabilities. One head or ten. No runtime experiment.',results=results)
if __name__=='__main__':print(json.dumps(main(),indent=2))
