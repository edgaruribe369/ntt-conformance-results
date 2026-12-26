"""Numerical phase-area quadrature. No device inputs."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import pi, sqrt, exp
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr

def w0(c):
    return 1/12+sum((-1)**k*exp(-(pi*k*c)**2/8)/(pi*k)**2 for k in range(1,11))

critical=brentq(lambda c:c*c/4+w0(c)-5/8,1,2,xtol=1e-14)

def density(c,N):
    # Inverse optimizer A=y-W'(y)/2, y=1/2+c Z/4 mod 1.
    if c==0: return 1/sqrt(2)-3*sqrt(2)*np.log(3)/8
    s=c/4
    z=(np.arange(N)+.5)*(9/N)
    f=np.exp(-.5*z*z)/sqrt(2*pi)
    y=(s*z)%1-.5
    W=y*y+s*s
    deriv=y.copy()
    for j in range(5):
        for side in [-1,1]:
            d=j+.5-side*y
            tail=ndtr(-d/s)
            W-=2*(s*np.exp(-.5*(d/s)**2)/sqrt(2*pi)-d*tail)
            deriv-=side*tail
    g=.625-c*c/4-(W-deriv**2)
    v=np.sqrt(np.clip(g/2,0,.25))
    return float((4*np.minimum(v,.5-v)*f).sum()*18/N)

def total(N):
    h=critical/N
    return sum(2*c*density(c,2*N) for c in (np.arange(N)+.5)*h)*h

if __name__=="__main__":
    print('c*, u*',critical,critical**2)
    assert 2.19372<critical**2<2.19374
    for c in [0,.25,.5,.75,1,1.2,1.3,1.4,1.45,1.48,1.5]:
        print(c,density(c,8192))
    for N in [256,512,1024]:
        print('N, integral',N,total(N))
