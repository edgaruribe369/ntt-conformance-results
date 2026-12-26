"""Regression and small matrix tests independent of the scalar optimization."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import product
from functools import reduce
from pathlib import Path
import csv
import numpy as np
import certificate as cert
from interval import lower, list_size, perpendicular

def regression():
    with Path(__file__).with_name('exact.csv').open() as f:
        stored = list(csv.reader(f))[1:]
    assert len(stored)==32
    for n, saved in enumerate(stored,1):
        result = cert.row(n)
        assert list(map(str, result))==saved
        _,_,_,_,winner,p,a,b,_,den = result
        assert winner==("parallel" if n in {*range(1,8),9,10,12,15} else "perpendicular")
        assert (a,b)==tuple(v<<n for v in perpendicular(n))
        if n>=16:
            assert lower(n,list_size(n))<=p
        if n in [7,8,9]:
            d = cert.Surd(a-p,b)
            x,y = d.times(1000*d.sign(),0)
            assert cert.Surd(x-n*den,y).sign()>0
        if n<=10:
            assert max(lower(n,k) for k in range(1,2**n+1))==p
    print("32 exact rows, 3 strict margins and all list sizes through n=10 passed")

def test_probe(weights,radii,directions,n,seed):
    rng = np.random.default_rng(seed)
    m = 2**n
    labels = list(product(range(len(weights)),repeat=n))
    signs = list(product([-1,1],repeat=n))
    masses = np.array([[np.prod([weights[i]*(1+b*radii[i])/2
                                 for i,b in zip(A,B)])
                        for B in signs] for A in labels])
    ordered = np.sort(masses)[:,::-1]
    advantages = ordered.sum(axis=0).cumsum()-np.arange(1,m+1)/m
    k = 1+int(np.argmax(advantages))
    target = advantages[k-1]
    lo, hi = ordered[:,k], ordered[:,k-1]
    t = lo.copy()
    # Fill replacement thresholds to sum to 1/m up to roundoff.
    for i in range(len(t)):
        t[i] += min(hi[i]-lo[i],max(0,1/m-t.sum()))
    assert abs(m*t.sum()-1)<1e-12 and min(t)>=0
    signed = []
    for A, threshold in zip(labels,t):
        for B in signs:
            effect = reduce(np.kron, [weights[i]*(np.eye(2)+b*radii[i]*directions[i])/2
                                      for i,b in zip(A,B)])
            signed.append(effect.T-threshold*np.eye(m))
    signed = np.array(signed)
    vals,vecs = np.linalg.eigh(signed)
    absolute = (vecs*abs(vals[:,None,:]))@vecs.conj().transpose(0,2,1)
    np.testing.assert_allclose(absolute.sum(axis=0),2*target*np.eye(m),atol=2e-12,rtol=0)
    def distance(L):
        return np.abs(np.linalg.eigvalsh(L@signed@L.conj().T)).sum()/2
    assert abs(distance(np.eye(m)/np.sqrt(m))-target)<2e-12
    for _ in range(8):
        L = rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
        assert distance(L/np.linalg.norm(L))<=target+2e-12

if __name__=="__main__":
    if not __debug__: raise SystemExit("Enable assertions")
    regression()
    X,Y,Z = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    for n in [1,2,3]:
        test_probe([.5,.5],[2/3,0],[X,Y],n,42+n)
        test_probe([.5,.5],[np.sqrt(2)/3]*2,[Y,Z],n,84+n)
        test_probe([.2,.3,.5],[.12,.53,.86],[X,Y,(X+Y+Z)/np.sqrt(3)],n,126+n)
    print("9 matrix tests with Bell and 72 random reference inputs passed")
