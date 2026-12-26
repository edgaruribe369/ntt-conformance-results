"""Exact classification, implementation, converse and layout regressions."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from io import StringIO
from itertools import combinations
from fractions import Fraction
import numpy as np
import classes
from audit import close, check_seed
from independent import sharp, encoding, check, path
import layout

def graph_classes():
    assert classes.classify(1)=={13:224}
    assert classes.classify(2)=={}
    assert classes.classify(3)=={1:448,9:112}
    z = [1,-1,1,-1,1,-1,-1j]
    for p in [1/100,1/20]:
        delta = np.sqrt(1-20*p)
        v = np.zeros(128,complex)
        for u,row in enumerate(classes.H):
            w = (2-3j+sum(t*s for t,s in zip(row,z)))/np.sqrt(20)
            close(abs(w),1)
            mask = sum((t<0)<<j for j,t in enumerate(row))
            v[mask] = np.sqrt(1+delta)/4
            v[127-mask] = np.conj(w)*np.sqrt(1-delta)/4
        check_seed(v,p)
        _,f,c = check(v)
        close(abs(c)**2,np.full(7,p))
        close(f[:6,6],np.full(6,(1+np.sqrt(1-2*p))/2))
    print("8064 signed colourings and star witnesses passed")

def general():
    # Synthetic erased channels, not a claim of seven-site realizability.
    P = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
    rng = np.random.default_rng(769)
    for _ in range(96):
        a,b = rng.normal(size=(2,3))+1j*rng.normal(size=(2,3))
        C = np.kron(np.einsum('i,ijk->jk',a,P),np.eye(2))+np.kron(np.eye(2),np.einsum('i,ijk->jk',b,P))
        C *= rng.uniform(.05,.98)/np.linalg.norm(C,2)
        s = np.linalg.svd(C,compute_uv=False)**2
        m = s.mean()
        t = 1/(1+np.sqrt(1-m))
        X = np.zeros((8,8),complex)
        X[:4,4:] = C
        X[4:,:4] = C.conj().T
        rho = (np.eye(8)+X)/8
        bound = np.trace(rho@np.linalg.inv(np.eye(8)+t*X)).real
        close(bound, np.mean((1-t*s)/(1-t*t*s)))
        assert bound <= (1+np.sqrt(1-m))/2+1e-12
    print("96 nonnormal channel block checks passed")

def maps():
    for j in range(99):
        check_seed(sharp(j/784),j/784)
    with open('path.csv') as file:
        data=layout.read_counts(file)
    with open('shift.csv') as file:
        shift=layout.read_counts(file)
    uniform = {x:1 for x in combinations(range(7),2)}
    for p in [Fraction(0),Fraction(1,64),Fraction(1,16),Fraction(1,8)]:
        _,f,_ = check(sharp(float(p)))
        lo,hi=path(f)
        r=layout.report(data,data,p,60000)
        close(r['grouped_F'],lo[0])
        close(r['chosen_F'],hi[0])
        close(r['random_layout_expected_F'],f.sum()/42)
        close(layout.report(data,shift,p)['conditional_gain_over_grouped'],-r['conditional_gain_over_grouped'])
        close(layout.report(data,uniform,p)['conditional_gain_over_grouped'],0)
        for d in (data,shift,uniform):
            sites=layout.order(layout.choose(d))
            close(layout.report(d,d,p)['chosen_F'],sum(n*f[sites[i],sites[j]] for (i,j),n in d.items())/sum(d.values()))
    for s in ['','0,1,0','2,2,2','1,7,1','0,1,-7','0,1,4\n0,1,2']:
        try: layout.read_counts(StringIO('i,j,count\n'+s))
        except ValueError: continue
        raise AssertionError(s)
    print('99 parity-weighted seeds, placement enumeration and CSV checks passed')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    graph_classes()
    general()
    maps()
