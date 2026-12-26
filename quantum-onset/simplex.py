"""Independent support, primal, dual, and entangled-probe checks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as Q
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions are required.")

rng = np.random.default_rng(36178914)
TOL = 2e-10


def projector(v):
    return np.outer(v, v.conj())


def close(x, y):
    assert np.max(np.abs(x-y)) < TOL, (x, y)


def random_array(*shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def test_support(d, rank):
    a = random_array(d, rank)
    p, _ = np.linalg.qr(a)
    P = p @ p.conj().T
    b = random_array(d, rng.integers(1,d+1))
    v, s = a @ a.conj().T, b @ b.conj().T
    u = rng.uniform(.00001,.99999)
    B = v/np.trace(v) - (1-u)*s/np.trace(s)
    vals, vec = np.linalg.eigh(B)
    pos = vec[:, vals>1e-12]
    assert np.trace(pos.conj().T @ P @ pos).real + TOL >= (1+np.sqrt(u*(2-u)))/2


def test_rank_one(u):
    # For a pure centre, an angle with squared sine u/2 attains the lemma.
    v = np.array([np.sqrt(1-u/2), np.sqrt(u/2)])
    B = np.diag([1., 0.]) - (1-u)*projector(v)
    vals, vec = np.linalg.eigh(B)
    assert vals[0] < 0 < vals[1]
    close(abs(vec[0,1])**2, (1+np.sqrt(u*(2-u)))/2)


def example(d, e):
    r = d-1
    I = np.eye(d)
    h = np.full(d,1/np.sqrt(d))
    P = I-projector(h)
    U = np.sqrt(d/r)*P
    s = e*(2*r-1-r*e)/(4*(1-e))
    W = np.sqrt(1-s)*U + np.sqrt(s)*h
    z = np.sqrt(e*(2*r-1-r*r*e)/(1-e))
    R = np.array([(P-projector(u)+(1-r*e)*projector(w))/r for u,w in zip(U,W)])
    close(R.trace(axis1=1,axis2=2),1-e)
    assert np.linalg.eigvalsh(R).min() > -TOL
    assert np.linalg.norm(R[0]@R[1]-R[1]@R[0]) > 1e-10
    first = e*np.array([projector(x) for x in I])
    actual = (first,R)
    predicted = (e*(1-1/d)+((r-1)*e+(1-e)*z)/(2*r), e+(z-r*e)/(2*r))
    costs = []
    for m, target in zip((1-e,1.),predicted):
        q = np.array([1-m,m])
        diff = np.array(actual) - np.array([(1-m)*I/d,m*P/r])[:,None]
        # Direct trace distances for d distinct preparations.
        eig, vec = np.linalg.eigh(diff)
        by_letter = np.sum(np.abs(eig), axis=(0,2))/2
        close(by_letter,target)
        costs.append(by_letter.mean())
        # Diagonalize the actual matrices, filling zero eigenspaces on the
        # receiver only. No simplex symmetry assumed in computing the dual.
        score = 0.
        lam = []
        for k in (0,1):
            use = eig[k] > (1e-12 if k==0 else -1e-12)
            effect = (vec[k]*use[:,None,:]) @ vec[k].transpose(0,2,1)
            score += np.mean((effect@actual[k]).trace(axis1=1,axis2=2))
            lam.append(np.linalg.eigvalsh(effect.mean(axis=0))[-1])
        close(score-np.dot(q,lam),target)
        close(lam[0],1/d)
        assert lam[1] > lam[0]
        # Probe a coherent superposition of input letters, retaining a reference.
        X = random_array(d,d)
        X /= np.linalg.norm(X)
        refs = np.array([projector(x) for x in X])
        cost = 0.
        for k in (0,1):
            out = sum(np.kron(a,b) for a,b in zip(diff[k],refs))
            cost += np.abs(np.linalg.eigvalsh(out)).sum()/2
        assert cost <= target+TOL
    gain = costs[0]-costs[1]
    A, B = 1-1/d-1/(2*r), 1/d-1/(2*r)
    close(gain, e*(A-z/(2*r)))
    assert gain < e*(A-2*B*np.sqrt(e)/3)
    assert gain > e*(1-2/d)
    return gain/e


if __name__ == "__main__":
    n = 0
    for d in range(2,11):
        for rank in range(1,d+1):
            for _ in range(32):
                test_support(d,rank)
                n += 1
    for u in np.linspace(.000001, .999999, 512):
        test_rank_one(u)
    print(n, "random support bounds and 512 equality cases passed")
    n = 0
    for d in range(3,10):
        for e in np.geomspace(.01/(d-1),.000001/(d-1),13):
            slope = example(d,e)
            n += 1
        print(f"d={d}, small-budget gain/budget={slope:.8f}, limit={1-1/d-1/(2*(d-1)):.8f}")
    print(n, "two-flag laws passed at both simulated weights")
    e = Q(1,200)
    assert e*(3-2*e)/(4*(1-e)) == Q(299,79600)
    assert e*(3-4*e)/(1-e) == Q(149,9950) < Q(1,9)
    print("Qutrit rational inputs and strict improvement verified")
    print("Absolute tolerance 2e-10 for floating point equality checks")
