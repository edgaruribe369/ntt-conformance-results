"""Local numerical checks for a uniform single-excitation anchor on a ring."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import cos, pi, sin, sqrt
import numpy as np

rng = np.random.default_rng(310802)
tol = 1e-9


def check(ok):
    if not ok:
        raise ArithmeticError("Uniform anchor check failed")


def adj(M):
    return M.swapaxes(-1,-2).conj()


def local_bases():
    return (np.array([[1,0,0,0],[0,1,1,0]],complex).T * [1,1/sqrt(2)],
            np.array([[0,-1,1,0],[0,0,0,1]],complex).T * [1/sqrt(2),1])


def move_pair(state,n,i):
    return np.moveaxis(state.reshape([2]*n),(i,(i+1)%n),(0,1)).reshape(4,-1)


def verify(n,a,entry,sharp=False):
    P,Q = local_bases()
    beta = sqrt(2*(1-a*a)/n)
    u = np.zeros(2**n,complex)
    u[0] = a
    u[2**np.arange(n)] = beta/sqrt(2)
    check(np.linalg.norm(adj(entry)@entry-np.eye(2)) < tol)
    rows = []
    for i,A in enumerate(Q@entry@adj(P)):
        U = move_pair(u,n,i)
        check(np.linalg.matrix_rank(U,tol=1.e-9)==2)
        check(np.linalg.norm(adj(Q)@U)<tol)
        e = np.moveaxis((A@U).reshape([2]*n),(0,1),(i,(i+1)%n)).ravel()
        check(abs(np.vdot(u,e))<tol and abs(np.vdot(e,e)-1)<tol)
        rows.append(e)
    total = np.sum(rows,axis=0)
    observed = np.vdot(total,total).real-n
    x,z,y,t = entry.reshape(n,4).T
    c,d = a*x+beta*z, a*y+beta*t
    S = lambda h: np.roll(h,-1)
    formula = (-np.vdot(c,S(c)) - (n-2)*beta**2/2*np.vdot(x,S(x))
               + beta*np.vdot(d,S(x)-np.roll(x,1)) + beta**2*np.vdot(y,S(y))).real
    check(abs(observed-formula)<tol)
    gamma = cos(pi/n) if n%2 else 1.
    check(observed <= n*gamma+2*(1-a*a)*(1-gamma**2)/gamma+tol)
    check(observed <= n+tol)
    if not sharp:
        return
    v = total/np.linalg.norm(total)
    target = sqrt((1+(3*cos(pi/5)+4*sin(pi/5))/5)/5)
    check(abs(np.linalg.norm(total)/n-target) < tol)
    for i in range(n):
        U, V = move_pair(u,n,i), move_pair(v,n,i)
        X = U@adj(V)
        anchor = U@adj(U)
        # Compute the support independently of the paired bases.
        lam, basis = np.linalg.eigh(anchor)
        null = basis[:,lam<1.e-12]
        eta = np.linalg.svd(X@null,compute_uv=False).sum()
        check(abs(eta-target)<tol)
    print(f"Five matching cut amplitudes: {target:.11f}")


if __name__ == "__main__":
    count = 0
    for n in range(5,12):
        for a in [0., .05, .45, .8, .99, .99999]:
            for _ in range(12):
                z = rng.normal(size=(n,2,2))+1j*rng.normal(size=(n,2,2))
                verify(n,a,np.linalg.qr(z)[0])
                count += 1
    print(count,"anchor and unitary checks passed on rings of lengths 5 through 11")
    x = np.exp(4j*pi*np.arange(5)/5)
    verify(5,0.,x[:,None,None]*np.diag([1,1j]),sharp=True)
