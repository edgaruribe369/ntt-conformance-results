# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Large-group scaling and exact checks of the singleton formula."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from math import exp,log,log1p,prod,comb
import json
import numpy as np
from scipy.stats import binom

def singleton(n,totals):
    # The n factors giving the largest probability of no live shorts.
    q=sorted((max(F(0),1-F(i,j)) for i in totals for j in range(1,n+1)),reverse=True)
    return 1-prod(q[:n])

def singleton_tests():
    scenarios=prefixes=0
    # Enumerate occupancy vectors directly, including repeated labels.
    for n in range(2,8):
        for g in range(1,5):
            loads=[v for v in product(range(n+1),repeat=g) if 0<sum(v)<=n]
            for z in combinations_with_replacement(range(1,n+1),g):
                if z[0]!=1:continue
                scenarios+=1
                cap=F(1)
                for v in loads:
                    zero=prod(F(comb(n-i,j),comb(n,j)) for i,j in zip(z,v))
                    cap=min(cap,F(n,sum(v))*(1-zero))
                    prefixes+=1
                if cap!=singleton(n,z):raise ArithmeticError("uniform singleton")
    return dict(scenarios=scenarios,subset_loads=prefixes)

def means(n):
    # DP over the number of short releases so far, with one row per minimum.
    h=np.eye(n+1)[:,0:1]*0+1
    for t in range(n):
        j=np.arange(t+1)
        accept=np.maximum(0,np.arange(n+1)[:,None]-j)/(n-j)
        new=np.zeros((n+1,t+2))
        new[:,:-1]+=h*(1-accept)
        new[:,1:]+=h*accept
        h=new
    m=h@np.arange(n+1)
    if np.max(abs(h.sum(axis=1)-1))>1e-12:raise ArithmeticError("probabilities")
    if np.min(m-np.arange(n+1)*(1-(1-1/n)**n))< -1e-10:raise ArithmeticError("ratio")
    return m

def summary(n,g,p,mu):
    # Compute powers of the lower tail's complement in log space.
    cdf=binom.cdf(np.arange(n),n,p)
    with np.errstate(divide='ignore'):
        tail=np.exp(float(g)*np.log1p(-cdf))
    values=-np.diff(np.r_[1.,tail,0])
    return {'n':n,'groups':g,'p':p,'chance_positive':round(float(tail[0]),12),
            'mean_min':round(float(tail.sum()),12),
            'thinning':round(float(values@mu),12),
            'product':round(n*p**g,12)}

def main():
    cases=[]
    for n in (4,8,16,32,64,128):
        m=means(n)
        if abs(m[1]-(1-(1-1/n)**n))>1e-12:raise ArithmeticError("one")
        for exponent in (n//2,n,n+n//2):
            cases.append(summary(n,2**exponent,.5,m))
    return dict(singleton=singleton_tests(),critical_limit=round((1-exp(-1))*exp(-1),12),
                examples=cases)
if __name__=='__main__':print(json.dumps(main(),indent=2))
