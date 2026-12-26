"""Cross-check phase areas by Fourier series and grid maximization.
Check numerical binomial recurrences against independently certified intervals.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from pathlib import Path
from math import sqrt,pi,exp
import csv
import numpy as np
from rates import critical,density,total
from central import scores

def area(c,N=1024):
    a=np.arange(N)/N
    w=np.full_like(a,1/12)
    for j in range(1,96):
        w+=(-1)**j*exp(-pi*pi*c*c*j*j/8)*np.cos(2*pi*j*a)/(pi*j)**2
    z=a[:,None]-a
    U=(w-(z-np.rint(z))**2).max(axis=1)
    g=.625-c*c/4-U
    b=(np.arange(N)+.5)/N-.5
    return np.mean((2*b*b>g[:,None])!=(2*(.5-abs(b))**2>g[:,None]))

def main():
    if not __debug__: raise SystemExit("Enable assertions")
    rows=list(csv.DictReader(Path(__file__).with_name('million.csv').open()))
    assert len(rows)==3
    for row in rows:
        n=int(row['n'])
        a,b,q=scores(n,np.sqrt(np.longdouble(n))/1000)
        for key,value in [('P',a),('Q',b)]:
            assert abs(value-np.longdouble(row[key+'_low']))<5e-12
        assert np.sign(a-b)==(1 if n%2 else -1)
    print("Three numerical cross-checks passed")
    for c in [.25,.5,.75,1,1.20,1.30,1.40,1.45,1.48,1.5]:
        alternate=area(c)
        usual=density(c,8192)
        print(c,round(usual,7),round(alternate,7))
        assert abs(alternate-usual)<.0002
    assert 2.193728<critical**2<2.193729
    counts=[total(k) for k in [256,512,1024]]
    assert max(counts)-min(counts)<.00015 and abs(counts[-1]-1.04682)<.0001
    print("Integral estimates",counts)
if __name__=='__main__': main()
