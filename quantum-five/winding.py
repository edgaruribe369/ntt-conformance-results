"""Phase closure, finite-length loss and direct physical local actions."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import atan, cos, pi, sqrt
import numpy as np


def require(ok):
    if not ok:
        raise ArithmeticError("Phase-run check failed")


def test(n):
    delta = atan(4/(n-2))
    L = sqrt((n-2)**2+16)
    w = (n%2)*pi
    m = round((n+w/delta)/2)
    eps = (w-(2*m-n)*delta)/n
    require(0<=m<=n and abs(eps)<=delta/n+1.e-12)
    d = eps+np.where(np.arange(n)<m,delta,-delta)
    x = (-1.)**np.arange(n+1)*np.exp(1j*np.r_[0.,d.cumsum()])
    require(abs(x[-1]-1)<1.e-10)
    x = x[:-1]
    v = np.roll(x,-1)-np.roll(x,1)
    t = np.exp(1j*np.angle(v))
    C = (-(n-2)*np.vdot(x,np.roll(x,-1))+2*np.vdot(t,v)).real/n
    gain = C/n
    require(-1.e-12<=L/n-gain <= L/n*(1-cos(delta/n))+8*(1+1/n)*delta/n**2+1.e-12)
    if n<=12:
        # Independently evaluate actual state vectors in the full qubit basis.
        N = 2**n
        labels = np.arange(N).reshape((2,)*n)
        u = np.zeros(N)
        u[2**np.arange(n)] = 1/sqrt(n)
        r = np.array([0.,-1.,1.,0.])/sqrt(2)
        P = np.column_stack([np.eye(4)[0],abs(r)])
        Q = np.column_stack([r,np.eye(4)[-1]])
        total = np.zeros(N,complex)
        for j in range(n):
            ids = np.moveaxis(labels,(j,(j+1)%n),(0,1)).reshape(4,-1)
            total[ids] += Q@np.diag([x[j],t[j]])@P.T@u[ids]
        require(abs(np.linalg.norm(total)**2/n-1-gain)<1.e-10)
    if n in (99,100,999,1000):
        print(f"n={n}: phase-run lower bound for nH(W_n)^2 = {1+gain:.10f}")


if __name__ == "__main__":
    for n in range(6,1001):
        test(n)
    print("995 phase-run tests including 7 direct tensor checks")
