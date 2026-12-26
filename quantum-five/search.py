"""Deterministic numerical lower bounds for selected five-qubit anchors.

Alternating maximization does not certify the global optimum. For each pair
of singular subspaces, optimize the local contraction by a polar factor,
then optimize the common second codeword. Independently check the resulting
scores against trace norms computed with the reduced support projections.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt
import numpy as np

rng = np.random.default_rng(84101)
tol = 1.e-9
starts = 8
iterations = 36


def check(ok):
    if not ok:
        raise ArithmeticError("Alternating search diagnostic failed")


def adj(X):
    return X.swapaxes(-1,-2).conj()


def unit(X):
    return X/np.linalg.norm(X,axis=-1,keepdims=True)


def normal(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


# Compound basis indices for five cyclic cuts and their inverses.
idx = np.stack([np.moveaxis(np.arange(32).reshape([2]*5),
                            (i,(i+1)%5),(0,1)).ravel() for i in range(5)])
restore = np.argsort(idx,axis=1)


def lower_bound(u):
    u = unit(u)
    U = u[idx].reshape(5,4,8)
    P, sig, _ = np.linalg.svd(U,full_matrices=False)
    check(np.all((sig < 1.e-12) | (sig > 1.e-6)))
    ranks = (sig>1.e-10).sum(axis=1)
    selectors = []
    for k in sorted(set(ranks)):
        ids = np.flatnonzero(ranks==k)
        check(0 < k < 4)
        Q = P[ids,:,k:]
        M = adj(P[ids,:,:k])@U[ids]
        selectors.append((ids,Q,M))
    v = normal(starts,32)
    v = unit(v-np.outer(v@u.conj(),u))
    previous = np.zeros(starts)
    for _ in range(iterations):
        V = v[:,idx].reshape(starts,5,4,8)
        directions = np.zeros_like(V)
        values = np.zeros(starts)
        for ids,Q,M in selectors:
            L,s,R = np.linalg.svd(adj(Q)@V[:,ids]@adj(M),full_matrices=False)
            directions[:,ids] = Q@(L@R)@M
            values += s.sum((1,2))/5
        check(np.all(values>=previous-tol))
        E = np.take_along_axis(directions.reshape(starts,5,32),restore[None],axis=2)
        avg = E.mean(axis=1)
        check(np.max(abs((avg*v.conj()).sum(1)-values))<tol)
        previous = np.linalg.norm(avg,axis=1)
        check(np.all(previous>=values-tol))
        v = unit(avg)
    check(np.max(abs(v@u.conj())) < tol)
    # Recompute eta using a different decomposition and explicit density matrices.
    V = v[:,idx].reshape(starts,5,4,8)
    score = np.zeros(starts)
    for i,k in enumerate(ranks):
        eig,B = np.linalg.eigh(U[i]@adj(U[i]))
        check(max(abs(eig[:-k]))<1.e-12 and eig[-k]>5.e-13)
        score += np.linalg.svd(U[i]@adj(V[:,i])@B[:,:-k],compute_uv=False).sum(1)/5
    check(np.all(score>=previous-tol))
    check(np.all(score<=5**(-.25)+tol))
    return score.max(), tuple(sorted(ranks))


def anchors(family):
    bits = ((np.arange(32)[:,None]>>np.arange(5))&1)
    count = bits.sum(1)
    for _ in range(24):
        if family == "weighted W":
            u = np.zeros(32)
            u[2**np.arange(5)] = 10**rng.uniform(-1.,0.,5)
        elif family == "vacuum plus W":
            u = (count<=1)*normal(32)
        elif family == "two products":
            angles = rng.uniform(.15,np.pi/2,5)
            u = normal(1)*np.prod(np.where(bits,np.sin(angles),np.cos(angles)),1)
            u[0] += 1
        elif family == "mixed ranks":
            u = np.zeros(32,complex)
            u[[0,31,3]] = normal(3)
            for i in range(5):
                # Nonsingular local filters mixing adjacent-pair support vectors.
                A = np.eye(2)+.15*normal(2,2)
                u = np.moveaxis(np.tensordot(A,u.reshape([2]*5),axes=(1,i)),0,i)
        else:
            u = normal(6)[count]
        yield u.ravel()


if __name__ == "__main__":
    print(f"{starts} starts, {iterations} alternating sweeps per anchor")
    for fam in ("weighted W","vacuum plus W","two products","mixed ranks","symmetric"):
        rows = [lower_bound(u) for u in anchors(fam)]
        profiles = sorted(set(ranks for _,ranks in rows))
        score = max(s for s,_ in rows)
        check(len(profiles)==1)
        profile = "".join(str(i) for i in profiles[0])
        print(f"{fam}: {len(rows)} anchors, sorted ranks {profile}, best found {score:.6f}")
    print(f"Vacuum benchmark: {sqrt(2/5):.6f}")
