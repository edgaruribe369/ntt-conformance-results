"""Exact Bernstein certificate and numerical tensor checks for weighted W anchors."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import comb, sqrt
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError("Weighted W check failed")


def trans(A):
    return A.swapaxes(-1,-2)


def scaled(b, numerator, denominator):
    # For integer b these operations use arbitrary-precision Python integers.
    n = b.shape[-1]
    I = np.eye(n,dtype=b.dtype)
    S = np.roll(I,1,axis=1)
    a,c = np.roll(b,-1,-1),np.roll(b,-2,-1)
    N = (b*b).sum(axis=-1)[...,None,None]
    B = (b*b+a*a)[...,None]*I
    F = (b*c)[...,None]*S
    P = (N-(b*b+c*c)[...,None])*F
    J,K = F+trans(F),F-trans(F)
    r,s = numerator,denominator
    A = r*B+s*J
    Y = s*N*I-A
    M = r*s*(N*B+P+trans(P))-r*r*(B@B)-s*s*(trans(K)@K)
    return A,Y,M


def bernstein():
    # Evaluate on 36,37,...,40 in each coordinate and interpolate each axis.
    b = (36+np.moveaxis(np.indices([5]*5),0,-1)).astype(object)
    vals = np.stack(scaled(b,21,25),axis=5)
    sample = np.array([[comb(4,k)*j**k*(4-j)**(4-k) for k in range(5)]
                       for j in range(5)],dtype=object)
    inv = np.array([[36,0,0,0,0],[-39,144,-108,48,-9],[26,-128,240,-128,26],
                    [-9,48,-108,144,-39],[0,0,0,0,36]],dtype=object)
    check(np.array_equal(inv@sample,36*4**4*np.eye(5,dtype=object)))
    for _ in range(5):
        vals = np.tensordot(inv,vals,axes=(1,4))
    h = vals.reshape(-1,5,5)
    check(isinstance(h[0,0,0],int) and np.array_equal(h,trans(h)))
    # Positive pivot and positive definite Schur complement, scaled by pivot.
    for k in range(5):
        check(np.all(h[:,0,0]>0))
        h = h[:,:1,:1]*h[:,1:,1:]-h[:,1:,:1]*h[:,:1,1:]
    print(len(h),"positive definite Bernstein coefficient matrices (exact integers)")


def verify(b,a,U,g):
    n = len(b)
    alpha = sqrt(1-a*a)
    L = np.sqrt(b**2+np.roll(b,-1)**2)
    u = np.zeros(2**n,complex)
    u[0], u[2**np.arange(n)] = a, alpha*b[::-1]
    total = u*0
    for i in range(n):
        p,q = b[i]/L[i], b[(i+1)%n]/L[i]
        basis = np.array([[1,0,0,0],[0,q,p,0]]).T
        out = np.array([[0,-p,q,0],[0,0,0,1]]).T
        pair = (i,(i+1)%n)
        cut = np.moveaxis(u.reshape([2]*n),pair,(0,1)).reshape(4,-1)
        check(np.linalg.norm(out.T@cut)<1.e-10)
        m = out @ U[i] @ basis.T @ cut
        total += np.moveaxis(m.reshape([2]*n),(0,1),pair).ravel()
    C = np.linalg.norm(total)**2-n
    S = np.roll(np.eye(n),1,axis=1)
    B = np.diag(L**2)
    F = np.diag(b*(S@S@b))@S
    K,J = F-F.T,F+F.T
    P = np.diag(1-b*b-(S@S@b)**2)@F
    x,z,y,t = U.reshape(n,4).T
    c,d = a*x+alpha*L*z, a*y+alpha*L*t
    xp = x/L
    formula = (-np.vdot(c/L,J@(c/L))-alpha**2*np.vdot(xp,(P+P.T)@xp)
               + 2*alpha*np.vdot(d,K@xp)+alpha**2*np.vdot(y,J@y)).real
    check(abs(C-formula)<1.e-10)
    A,Y,M = scaled(b,g,1)
    M /= g
    check(np.linalg.eigvalsh(np.stack([A,Y,M])).min()>-1.e-10)
    rhs = (1-g)*n*a*a + alpha**2*(np.vdot(xp,M@xp)+np.vdot(y,Y@y)).real
    check(n-C >= rhs-1.e-10 and rhs>=-1.e-10)
    if g==1:
        D = np.diag(S@b)+np.diag(S.T@b)@S.T
        V = np.diag(b)@S-np.diag(S@b)
        check(np.linalg.norm(D.T@D-A)<1.e-10)
        check(np.linalg.norm(D.T@(np.eye(n)-2*np.diag(b*b)-V.T@V)@D-M)<1.e-10)


if __name__ == "__main__":
    bernstein()
    rng = np.random.default_rng(4010)
    count = 0
    for n in range(5,12):
        for j in range(32):
            g = 21/25 if n==5 else 1.
            b = (rng.uniform(.9,1.,5) if n==5 else
                 np.ones(n) if n==6 else rng.uniform(.94,1.,n))
            U = rng.normal(size=(n,2,2))+1j*rng.normal(size=(n,2,2))
            verify(b/np.linalg.norm(b),rng.uniform(),np.linalg.qr(U)[0],g)
            count += 1
    print(count,"weighted tensor checks passed on rings of lengths 5 through 11")
