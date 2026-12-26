"""Cross-check by binomial CDFs and numerical optimization, without list_check."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import csv
from math import sqrt, pi, log
from pathlib import Path
import numpy as np
from scipy.stats import binom
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parent

def scores(n,m):
    k=np.arange(n+1)
    w=binom.pmf(k,n,0.5)
    def value(q):
        # Count minus signs. Fill all rows to a common fair quantile q.
        idx=binom.ppf(q,k,.5)
        f=(q-binom.cdf(idx-1,k,.5))/binom.pmf(idx,k,.5)
        p=.5-1/m
        return w @ (binom.cdf(idx-1,k,p)+f*binom.pmf(idx,k,p))-q
    result=minimize_scalar(lambda q:-value(q),method='bounded',
                           bounds=(1e-8,1-1e-8),options={'xatol':1e-13})
    assert result.success
    best=max(-result.fun,value(.5))
    z=np.arange(n+1)
    equal=.5*np.abs(binom.pmf(z,n,.5)-binom.pmf(z,n,.5+1/(sqrt(2)*m))).sum()
    return best,equal

def profile(t,even):
    a=t/2
    b=a/sqrt(2)-.5*even
    return -.375-(a-round(a))**2+2*(b-round(b))**2

def main():
    errors=[]
    with (ROOT/'late.csv').open() as f:
        for row in csv.DictReader(f):
            n,m=int(row['n']),int(row['m'])
            p,q=scores(n,m)
            errors.extend([abs(p-float(row['parallel'])),abs(q-float(row['perpendicular']))])
            assert (1 if p>q else -1)==int(row['sign_parallel_minus_perpendicular'])
    print('Maximum numerical discrepancy against late.csv',max(errors))
    assert max(errors)<2e-8
    with (ROOT/'early.csv').open() as f:
        for row in csv.DictReader(f):
            stop,m=int(row['first_failure']),int(row['m'])
            for n in {stop,stop-1}:
                p,q=scores(n,m)
                assert np.sign(p-q)==((-1)**n if n<stop else -1)
    x=(np.arange(2000)+.5)/4000
    hits=sum(np.count_nonzero(np.maximum(2*x*x,2*(.5-x)**2)>.375+a*a) for a in x)
    area=1/sqrt(2)-3*sqrt(2)*log(3)/8
    assert abs(hits/4_000_000-area)<1e-4
    print('Midpoint area',hits/4_000_000,'analytic area',area)
    print('n m scaled_finite_gap limiting_profile')
    for t in [.1,.6,1.4,2.0]:
        for n in [400,401,1600,1601]:
            m=round(n/t)
            p,q=scores(n,m)
            g=(p-q)*m*sqrt(pi*n)
            expected=profile(n/m,n%2==0)
            print(n,m,round(g,6),round(expected,6))
            assert abs(g-expected)<.08

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    main()
