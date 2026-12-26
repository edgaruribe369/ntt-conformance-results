"""Construct ordered local maps and a sparse signal for one W ring.

No arguments runs the checks. 'python3 encoder.py 35' writes CSV columns for
the diagonal map taking (00,s) into (r,11). See the preprint for conventions.
The phases are numerical approximations. solver.py certifies branch values.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import csv
import sys
from math import sqrt, pi, sin, cos
import numpy as np
from solver import certify, branches, R


def check(ok):
    if not ok:
        raise ArithmeticError("Signal check failed")


def eigen_gain(n):
    phi = pi*(2-n%2)/n
    return n*(4*sin(phi) - 2*(n-2)*sin(phi/2)**2)


def pick(n):
    if not 5 <= n <= 19999:
        raise ValueError("Demonstration range is 5 through 19999")
    if n < (29 if n%2 else 14):
        return None, eigen_gain(n)
    _, options = branches(n)
    iv = {m: certify(n,m) for m in options}
    best = max(iv, key=lambda m: iv[m][0])
    check(all(iv[best][0] > iv[m][1] for m in options if m != best))
    return best, sum(iv[best])/(2*R)


def phases(n, m):
    k = n-2
    if m is None:
        d = np.full(n,pi*(2-n%2)/n)
    else:
        s = np.where(np.arange(n)<m, 1., -1.)
        w = (n%2)*pi
        d = 2*(s+np.roll(s,-1))/k
        d += (w-d.sum())/n
        for _ in range(45):
            z = 2*s*np.cos((d+np.roll(d,1))/2)
            g = -k*np.sin(d)+z+np.roll(z,-1)
            d += g/k
            d += (w-d.sum())/n
        z = 2*s*np.cos((d+np.roll(d,1))/2)
        g = -k*np.sin(d)+z+np.roll(z,-1)
        check(np.max(abs(d)) < 1 and np.max(abs(g-g.mean())) < 1.e-10)
    x = (-1.)**np.arange(n)*np.exp(1j*np.r_[0.,np.cumsum(d[:-1])])
    t = np.exp(1j*np.angle(np.roll(x,-1)-np.roll(x,1)))
    return d,x,t


def amplitudes(x,t):
    """Small-system check only. Entry (i,j) is the coefficient of {i,j}."""
    n = len(x)
    y = x-np.roll(x,1)
    V = (y[:,None]+y[None,:])/sqrt(2*n)
    np.fill_diagonal(V,0)
    a = np.arange(n)
    b = (a+1)%n
    V[a,b] += sqrt(2/n)*t
    V[b,a] = V[a,b]
    norm = np.linalg.norm(V)/sqrt(2)
    return V/norm, norm


def verify(n):
    m,gain = pick(n)
    _,x,t = phases(n,m)
    V,norm = amplitudes(x,t)
    target = sqrt((2-2/n+gain/n**2)/n)
    check(abs(norm/n-target) < 1.e-12)
    cuts = []
    for i in range(n):
        j = (i+1)%n
        mask = (np.arange(n)!=i)&(np.arange(n)!=j)
        r = ((V[i,mask]-V[j,mask])/sqrt(2*n)).sum()
        q = sqrt(2/n)*V[i,j]
        cuts.append(abs(r)+abs(q))
        check(abs(r.conjugate()*x[i]+q.conjugate()*t[i]-cuts[-1]) < 1.e-10)
    check(abs(np.mean(cuts)-target)<1.e-12)
    if n in (5,12,14,27,29,35,249):
        print(f"n={n} m={m} mean={target:.11f} "
              f"eigen={sqrt((2-2/n+eigen_gain(n)/n**2)/n):.11f}")
    if n > 14:
        return
    # Independent 2^n-dimensional density-matrix check on every cut.
    u = np.zeros(2**n)
    u[2**np.arange(n)] = 1/sqrt(n)
    v = np.zeros_like(u,dtype=complex)
    i,j = np.triu_indices(n,1)
    v[2**i+2**j] = V[i,j]
    for i in range(n):
        def cut(a):
            return np.moveaxis(a.reshape([2]*n),(n-1-i,n-1-(i+1)%n),(0,1)).reshape(4,-1)
        A,B = cut(u),cut(v)
        _,P = np.linalg.eigh(A@A.T)
        eta = np.linalg.svd(A@B.conj().T@P[:,:2],compute_uv=False).sum()
        check(abs(eta-cuts[i])<1.e-11)
        # Physical decoder, with output order (logical, environment).
        D = np.array([[1,0,0,0],[0,1,1,0],[0,-1,1,0],[0,0,0,1]],complex)
        D[1:3] /= sqrt(2)
        D[2] *= x[i].conjugate()
        D[3] *= t[i].conjugate()
        check(np.linalg.norm(D.conj().T@D-np.eye(4))<1.e-12)
        pair = np.stack([D@A,D@B]).reshape(4,-1)/sqrt(2)
        rho = pair@pair.conj().T
        check(abs(np.trace(rho[::-1,:])-cuts[i])<1.e-11)


if __name__ == "__main__":
    if len(sys.argv)==1:
        for length in list(range(5,65))+[99,100,249,687,1591]:
            verify(length)
        print("65 sparse signal checks and 95 full density-matrix cuts with X correlations passed")
    else:
        n = int(sys.argv[1])
        m,gain = pick(n)
        d,x,t = phases(n,m)
        writer = csv.writer(sys.stdout)
        writer.writerow(["edge","increment","x_real","x_imag","t_real","t_imag"])
        for i in range(n):
            writer.writerow([i,d[i],x[i].real,x[i].imag,t[i].real,t[i].imag])
