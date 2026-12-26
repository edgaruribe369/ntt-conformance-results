"""Direct matrix checks for the four-pair construction and the linear bound."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from math import sqrt
import numpy as np

rng = np.random.default_rng(42062026)
eye = np.eye(8, dtype=complex)
P = np.diag([1., 1., 0., 0., 0., 0., 0., 0.])
tol = 2e-11


def need(v):
    if not v:
        raise ArithmeticError("Four-pair check failed")


def proj(v):
    return np.outer(v, v.conj())


def rand(d, k):
    return rng.normal(size=(d, k))+1j*rng.normal(size=(d, k))


def norm1(a):
    return np.linalg.svd(a, compute_uv=False).sum()


def channels():
    A, B = [], []
    for j in range(4):
        V, U = np.zeros_like(eye), np.zeros_like(eye)
        V[j%2, 2*j], V[1-j%2, 2*j+1] = 1/sqrt(2), 1
        U[j+2, 2*j] = 1/sqrt(2)
        A.extend([V, U])
        for l in range(2):
            W = np.zeros_like(eye)
            W[j//2, 2*j+l] = 1
            B.append(W)
    for ops in [A, B]:
        need(np.linalg.norm(sum(t.conj().T@t for t in ops)-eye)<tol)
    return np.array(A), np.array(B)


def outputs(psi, ops):
    # Column r of psi is the signal amplitude at reference label r.
    a = (ops@psi).transpose(0, 2, 1).reshape(len(ops), -1)
    return a.T@a.conj()


def costs(psi, p, e, A, B):
    r = np.kron(psi.T@psi.conj(), P/2)
    u = p*outputs(psi, A)-(p-e)*r
    v = (1-p)*outputs(psi, B)-(1-p+e)*r
    return (norm1(u)+norm1(v))/2


def spectra(A, B):
    count = 0
    for j in range(4):
        for z in [0., 1., *rng.uniform(size=30)]:
            phase = np.exp(2j*np.pi*rng.random())
            x = (sqrt(1-z)*eye[2*j]+phase*sqrt(z)*eye[2*j+1])[:, None]
            for p, e in [(.5,0.),(.5,.125),(.8,.2)]:
                H = p*outputs(x, A)-(p-e)*P/2
                T = np.sort([(p*z+e)/2, -(p-e)/2, p*(1-z)/2, *([0.]*5)])
                need(max(abs(np.linalg.eigvalsh(H)-T)) < tol)
                need(abs(costs(x,p,e,A,B)-.5)<tol)
                count += 1
    print(count, "pair spectra and product errors passed")


def matched(A, B):
    count = 0
    for p in [.3, .5, .9, .96]:
        for c in [.2,.03,.001,.0001]:
            s, a = c*c/4, 1-c*c/4
            score = 0
            T = np.zeros((16,16), complex)
            G = np.zeros_like(T)
            for j in range(4):
                psi = np.stack([sqrt(a)*eye[2*j],sqrt(s)*eye[2*j+1]],axis=1)
                f, K, L, g = eye[j+2],eye[j%2],eye[1-j%2],eye[j//2]
                U = proj(np.r_[f,np.zeros(8)])+proj(np.r_[K,L]/sqrt(2))
                V = proj(np.r_[g,np.zeros(8)])
                for e in [U,V]:
                    need(np.linalg.norm(e@e-e)<tol)
                T += U/4
                G += V/4
                score += np.trace(p*U@outputs(psi,A)+(1-p)*V@outputs(psi,B)).real/4
            need(abs(np.linalg.eigvalsh(T[:8,:8])[-1]-.25)<tol)
            need(abs(np.linalg.eigvalsh(G[:8,:8])[-1]-.5)<tol)
            # Optimize all conditional replacement states by spectral maximization.
            actual = score
            for mass, V in [(p,T),(1-p,G)]:
                actual -= mass*np.linalg.eigvalsh(a*V[:8,:8]+s*V[8:,8:])[-1]
            need(abs(actual-a/2-p*sqrt(a*s/2)-p*s/4)<tol)
            need(actual >= a/2+p*sqrt(a*s/2)-s-tol)
            count += 1
    print(count, "averaged matched tests against spectral best responses passed")


def shifted(A,B):
    n = 0
    for k in [2,3,5,8]:
        for p,e in [(.5,.1),(.9,.025),(.96,.04)]:
            for c in [.05,.01,.001,.0001]:
                for j in range(16):
                    q = rand(8, k)
                    if j%4 < 2:
                        q[2:,0] = 0
                    if j%4 == 1:
                        q[1,0] = 0
                    x = q[:,0]/np.linalg.norm(q[:,0])
                    w = q[:,1:]
                    w -= x[:,None]@(x.conj()[None,:]@w)
                    psi = np.column_stack([sqrt(1-c*c/4)*x,(c/2)*w/np.linalg.norm(w)])
                    R = psi.T@psi.conj()
                    need(2*(1-np.trace(R@R).real)<=c*c+tol)
                    need(costs(psi,p,e,A,B)<=.5+(8/e+1)*c*c/2+tol)
                    n += 1
    print(n, "shifted-source inequalities passed")


def cp_projection():
    n = 0
    for d in [3,4,8]:
        for k in [2,3]:
            for j in range(48):
                kraus = np.linalg.qr(rand(4*d,d))[0].reshape(4,d,d)
                Pk = np.linalg.qr(rand(d,d))[0][:,:1+j%(d-1)]
                proj_p = Pk@Pk.conj().T
                Q = np.eye(d)-proj_p
                v = np.linalg.qr(rand(d,k))[0]
                x = v[:,0]
                tail = (v[:,1:]@rand(k-1,k-1))
                tail /= np.linalg.norm(tail)
                def apply(H):
                    return sum(K@H@K.conj().T for K in kraus)
                A, B = apply(proj(x)), apply(tail@tail.conj().T)
                C = np.hstack([apply(np.outer(x,y.conj())) for y in tail.T])
                lhs = norm1(proj_p@C@np.kron(np.eye(k-1),Q))
                need(lhs**2 <= np.trace(proj_p@A).real*np.trace(Q@B).real+tol)
                n += 1
    print(n, "projected coherence bounds for random channels passed")


def finite():
    c, p, e = F(1,10000), F(24,25), F(1,25)
    s = c*c/4
    a = 1-s
    # Exact strict gain lower bound, using only the analytic certificate.
    lo = F(329,1000)
    penalty = c*lo+3*s/2+(8/e+1)*c*c/2
    need(penalty**2 < p*p*a*s/2)
    print("Exact finite certificate: gain/c > 0.329 at p=0.96, e=0.04, c=0.0001")


if __name__ == "__main__":
    pair = channels()
    spectra(*pair)
    matched(*pair)
    shifted(*pair)
    cp_projection()
    finite()
