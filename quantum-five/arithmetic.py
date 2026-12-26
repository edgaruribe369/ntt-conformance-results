"""Fourth-order arithmetic correction checked on the explicit trial phases."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError("Arithmetic phase-run check failed")


def test(n):
    k = n-2
    pi = np.arccos(np.longdouble(-1))
    w = (n%2)*pi
    m = round((n+k*w/4)/2)
    r = abs(2*m-n-k*w/4)
    check(0<m<n and 0<=r<=1)
    signs = np.where(np.arange(n)<m,1,-1)
    D = 2*(signs+np.roll(signs,-1)).astype(np.longdouble)/k
    d = D+(w-D.sum())/n
    check(abs(d.sum()-w)<1.e-11)
    phase = np.exp(1j*np.r_[0.,d.cumsum()])
    check(abs(phase[-1]-(-1)**n)<1.e-10)
    x = phase[:-1]*(-1.)**np.arange(n)
    direct = -k*np.vdot(x,np.roll(x,-1)).real+2*abs(np.roll(x,-1)-np.roll(x,1)).sum()
    # Signed lower bound, written without subtracting nearby cosines.
    delta = -2*k*(np.sin(d/2)**2).sum()+4*(signs*np.sin((d+np.roll(d,1))/2)).sum()
    check(direct >= n*k+delta-1.e-10*n*k)
    cost = k/2*((d-D)**2).sum()
    check(abs(cost-8*r*r/(n*k))<1.e-11)
    trial = n*n*(8-delta)
    target = 32+8*r*r
    return trial,target


if __name__ == "__main__":
    for n in range(6,2001):
        trial,target = test(n)
        if n >= 100:
            check(n*abs(trial-target)<1000)
        if n in (100,101,1000,1001,1999,2000):
            print(f"n={n}: trial coefficient {trial:.4f}, leading prediction {target:.4f}")
    print("1995 explicit trial checks. These do not optimize the full physical problem.")
