# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Block-paired differences in TLS bytes. No cryptographic keys or network."""
import json
from itertools import product
from pathlib import Path
from random import Random
from math import sqrt
from statistics import variance
from fractions import Fraction as F
from bonus import release,formula

def one(d,key):
    p=d['live_percent'][key]
    q=d['ten_group_reference_percent'] if len(p)==10 else d['four_group_reference_percent']
    count=d['repetitions_per_ordered_pair']
    g=len(q)
    L,H=d['short_record'],d['long_record']
    rng,internal=Random(d['seed']),Random(d['seed']+3)
    if len(d['live_percent'])!=1:
        raise ValueError('use independent follow-up seed')
    primary=scaled=0
    variances=[]
    gains=[]
    for s in product(range(g),repeat=2):
        effects=[]
        for j in range(count):
            x=tuple(int(rng.randrange(100)<p[i]) for i in s)
            r=[[int(rng.randrange(100)<v) for z in range(2)] for v in q]
            product_count=sum(a and all(r[k][i] for k in range(g) if k!=s[i]) for i,a in enumerate(x))
            new_count=sum(release(s,x,r,internal))
            primary+=2*H-product_count*(H-L)
            scaled+=2*H-new_count*(H-L)
            effects.append(F((new_count-product_count)*(H-L),2))
        gains.append(sum(effects)/count)
        variances.append(variance(effects))
    actual=d['results'][key]
    if (primary,scaled)!=(actual['product']['total_record_bytes'],actual['scaled']['total_record_bytes']):
        raise ArithmeticError('wire totals')
    effect=sum(gains)/g**2
    v=sum(variances)/(count*g**4)
    if 2*g**2*count*effect!=primary-scaled:raise ArithmeticError('pairing')
    rates=[[F(v,100) for v in row] for row in (p,q)]
    laws,diam,_=formula(*rates)
    if diam!=0:raise ArithmeticError('nonzero diameter')
    primary_short=F(4,5)
    for r in rates[1]:primary_short*=r
    exact=(laws[0][1]+laws[0][3]-primary_short)*(H-L)
    return dict(ordered_pairs=g*g,blocks_per_pair=count,per_response_sample_gain=float(effect),
                model_gain=float(exact),estimated_standard_error=sqrt(v),
                difference_in_standard_errors=float(effect-exact)/sqrt(v),
                positive_strata=sum(i>0 for i in gains),zero_strata=sum(i==0 for i in gains),
                negative_strata=sum(i<0 for i in gains),product_bytes=primary,scaled_bytes=scaled)

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('heterogeneous-results.json').read_text())
    print(json.dumps(dict(scope='Heterogeneous ten-group simulation only. Paired per-response byte difference, product minus scaled, stratified by ordered labels. Sampling unit is a pair. Standard error concerns synthetic draws only.',results=one(data,'ten')),indent=2))
