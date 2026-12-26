"""Check the affine witness, residual bounds and the Gaussian ceiling locally."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as Q
import mpmath as mp
import numpy as np


def check_witness():
    I, X, Y, Z = [np.array(a, complex) for a in
                  (np.eye(2), [[0,1],[1,0]], [[0,-1j],[1j,0]], np.diag([1,-1]))]
    B = np.stack([a.flatten()/np.sqrt(2) for a in [I, X, Y, Z]], axis=1)
    projector = lambda v: np.outer(v, v.conj())
    partial = lambda m, i: np.trace(m.reshape(2,2,2,2), axis1=i, axis2=i+2)
    J = B@np.diag([.5,.3,.1,.1])@B.conj().T + .3*np.kron(Z,I/2)
    K = B@np.diag([0,1/3,1/3,1/3])@B.conj().T
    assert np.linalg.eigvalsh(J).min() > 0
    assert np.linalg.eigvalsh(K).min() > -1e-14
    theta = np.arctan(.25)/2
    v = B[:,0]*np.cos(theta)+B[:,3]*np.sin(theta)
    T = projector(v)+projector(B[:,1])+(1-1/np.sqrt(17))*projector(B[:,2])
    U = 3*K
    for state, op in [(J,T),(K,U)]:
        assert np.max(np.abs(partial(state,0)-I/2)) < 1e-14
        assert np.linalg.eigvalsh(op).min() > -1e-14
        assert np.linalg.eigvalsh(op).max() < 1+1e-14
        # Exact optimization over all replacement states by largest eigenvalue.
        assert abs(np.linalg.eigvalsh(partial(op,1)/2).max()-.75) < 1e-14
    margin = np.trace(J@T+2*K@U)/3-.75
    assert abs(margin-(9+np.sqrt(17))/60) < 1e-14
    rows = [[Q(i,10) for i in (5,3,1,1)], [0]+[Q(1,3)]*3]
    weights = [Q(1,3), Q(2,3)]
    def cost(q):
        return sum(max(0, w*r-v/4) for w, v, row in
                   zip(weights,[q,1-q],rows) for r in row)
    knots = {Q(0), Q(1)}
    knots.update(4*r/3 for r in rows[0])
    knots.update(1-8*r/3 for r in rows[1])
    assert min((cost(q),q) for q in knots) == (Q(13,60),Q(2,15))
    assert cost(weights[0]) == Q(4,15)
    breaks = sorted(knots)
    assert breaks == [0,Q(1,9),Q(2,15),Q(2,5),Q(2,3),1]
    slopes = [(cost(b)-cost(a))/(b-a) for a,b in zip(breaks, breaks[1:])]
    assert slopes == [-1, -Q(1,4), Q(1,4), Q(1,2), Q(3,4)]
    print("Nonunital witness and five centered intervals passed")


def check_residual():
    # Cyclic construction. Minimize over two-flag transfers by evaluating all knots.
    n = 0
    for j in range(1,20):
        t = Q(j,20)
        p = 1-t
        for i in range(1,21):
            eps = Q(i,20)
            a = min(eps,t)
            target = p*a/(p+a)
            for K in (7, 31, 997, 65537):
                k = (K*p/(p+a)).__ceil__()
                def cost(q):
                    return 1-min(p,q*k/K)-min(t,(1-q)/K)
                lo,hi = max(Q(0),p-eps),min(Q(1),p+eps)
                pivots = [lo,hi,p*K/k,1-t*K]
                best = min(cost(q) for q in pivots if lo <= q <= hi)
                alpha = min(eps,best)
                gain = cost(p)-best
                assert 0 <= gain <= alpha*(1-best)/(alpha+1-best)
                assert cost(p) <= 2*best-best*best
                assert abs(cost(p+a)-t) <= Q(1,K)
                assert abs(cost(p)-t-target) <= Q(1,K)
                n += 1
    print(n,"exact cyclic and residual comparisons passed")


def check_rate():
    mp.mp.dps = 55
    Phi = mp.ncdf
    s_inf = 3*mp.sqrt(2)*mp.erfinv(mp.mpf(1)/3)
    values = []
    for c in map(mp.mpf, (1,2,4,8)):
        lo,hi = mp.mpf(0),c/2
        for _ in range(160):
            s = (lo+hi)/2
            if 3*Phi(s/3)-1 < 2*Phi(c/2)-Phi(c-s):
                lo = s
            else:
                hi = s
        e = 1/(1/mp.expm1(4*s*s/9)-1/mp.expm1(c*s-c*c/2))
        g = 3*Phi(s/3)-1-Phi(s)
        assert abs(g-(2*Phi(c/2)-Phi(c-s)-Phi(s))) < mp.mpf("1e-45")
        values.append((s,e,g))
    values.append((s_inf,1-mp.exp(-4*s_inf*s_inf/9),1-Phi(s_inf)))
    assert abs(1-Phi(s_inf)-mp.mpf(".098147079543623")) < mp.mpf("1e-15")
    for c,data in zip(("1","2","4","8","inf"),values):
        print(c,*[f"{float(x):.8f}" for x in data])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check_witness()
    check_residual()
    check_rate()
