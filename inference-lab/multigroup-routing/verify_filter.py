# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent finite checks of the posterior thinning algorithm.
Run python3 -B verify_filter.py | cmp - verify_filter-results.json.

The verifier works with explicit live masks and integer multiplicities. It
does not use the controller's posterior state or its update equations.
"""
from fractions import Fraction as F
from itertools import product
from math import comb,prod
from random import Random
import json

from thinning import probabilities,release


def require(test,msg):
    if not test:
        raise ArithmeticError(msg)


def populations(labels,totals):
    """Count completions of each live bit string at the specified totals."""
    n=len(labels)
    spare=[n-labels.count(g) for g in range(len(totals))]
    out={}
    for x in product(range(2),repeat=n):
        left=list(totals)
        for g,v in zip(labels,x):
            left[g]-=v
        if all(0<=i<=m for m,i in zip(spare,left)):
            out[x]=prod(comb(m,i) for m,i in zip(spare,left))
    require(sum(out.values())==prod(comb(n,i) for i in totals),"input normalization")
    return out


def oracle(n,k):
    """The ordered target with a denominator reduced only on successes."""
    for y in product(range(2),repeat=n):
        mass=F(1)
        used=0
        for bit in y:
            p=F(k-used,n-used)
            mass*=p if bit else 1-p
            if not mass:
                break
            used+=bit
        if mass:
            yield y,mass


def compare(labels,totals,law,rng):
    n=len(labels)
    k=min(totals)
    counts=populations(labels,totals)
    integrated={x:F(0) for x in counts}
    prefix={}
    pairs=0
    for y,target in law.items():
        rates=probabilities(labels,totals,y)
        require(len(rates)==n and all(0<=a<=1 for a in rates),"rates")
        # Accumulate exact likelihoods of this path for each possible input.
        weights=dict(counts)
        den=1
        for t,(bit,a) in enumerate(zip(y,rates)):
            key=y[:t]
            if key in prefix:
                require(prefix[key]==a,"anticipation")
            else:
                prefix[key]=a
                # Direct predictive from the complete prior on live masks
                # weighted by the likelihood of this observed prefix.
                predictive=F(sum(w for x,w in weights.items() if x[t]),sum(weights.values()))
                p=F(k-sum(key),n-sum(key))
                require(predictive>=p and a*predictive==p,"conditional mean")
            u,v=a.numerator,a.denominator
            den*=v
            for x in list(weights):
                factor=x[t]*u if bit else v-x[t]*u
                if factor:
                    weights[x]*=factor
                else:
                    del weights[x]
        require(F(sum(weights.values()),den*sum(counts.values()))==target,
                "output probability")
        for x,w in weights.items():
            require(all(a<=b for a,b in zip(y,x)),"work support")
            integrated[x]+=F(w,den*counts[x])
            pairs+=1
    # This also rules out leakage of mass onto target-impossible paths.
    require(all(w==1 for w in integrated.values()),"input row normalization")
    # One feasible live assignment and a fresh reference layout per case.
    # Altering the unused reference suffix must leave the sample unchanged.
    live=rng.choice(tuple(counts))
    left=list(totals)
    for g,x in zip(labels,live):
        left[g]-=x
    refs=[]
    flipped=[]
    for g,i in enumerate(left):
        a=labels.count(g)
        head=[1]*i+[0]*(n-a-i)
        rng.shuffle(head)
        refs.append(head+[0]*a)
        flipped.append(head+[1]*a)
    seed=rng.randrange(2**48)
    y=release(labels,live,refs,Random(seed))
    z=release(labels,live,flipped,Random(seed))
    require(y==z and y in law,"unused references")
    for t,b in enumerate(y):
        a=prefix[y[:t]]*live[t]
        require(a>0 if b else a<1,"sampler support")
    return len(counts),len(law),len(prefix),pairs


def test(g,n,rng):
    laws=[dict(oracle(n,k)) for k in range(n+1)]
    require(all(sum(law.values())==1 for law in laws),"target normalization")
    values=[0]*4
    for labels in product(range(g),repeat=n):
        for totals in product(range(n+1),repeat=g):
            v=compare(labels,totals,laws[min(totals)],rng)
            for i,d in enumerate(v):values[i]+=d
    cases=g**n*(n+1)**g
    result=dict(groups=g,slots=n,scenarios=cases,seeded_calls=2*cases)
    result.update(zip(('input_rows','output_paths','predictive_checks','positive_pairs'),values))
    return result


def main():
    rng=Random(20261222)
    cases=[test(g,n,rng) for g,m in ((2,5),(3,3),(4,2)) for n in range(1,m+1)]
    return dict(scope="Every ordered label vector and every tuple of augmented group totals. "
                "One sample per scenario repeated with the unused reference bits flipped.",
                cases=cases,totals={k:sum(r[k] for r in cases) for k in cases[0]
                                   if k not in ('groups','slots')})


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
