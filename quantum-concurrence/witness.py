"""Paired local tests of the concurrence bound. Model calculations only."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt, log
import numpy as np
from quadratic import I, sigma, circle, require


def flip(a):
    """Spin flip on one or two qubits by unitary conjugation after transposition."""
    y = sigma[1] if a.shape == (2, 2) else np.kron(sigma[1], sigma[1])
    return y @ a.T @ y


def bloch(v):
    return np.tensordot(v, sigma, axes=1)


def state(w, r):
    """Canonical purification with concurrence r and reduced Bloch axis w."""
    x = sqrt(1-r*r)
    a, b = sqrt((1+x)/2), sqrt((1-x)/2)
    root = ((a+b)*I+(a-b)*bloch(w))/2
    ket = root.flatten()
    return np.outer(ket, ket.conj()), root


def local_test(T, w, r, root):
    matrix = np.column_stack([r*T, sqrt(1-r*r)*(T @ w)])
    left, values, _ = np.linalg.svd(matrix)
    signal = left[:, 0]
    ref = (root @ bloch(T.T @ signal) @ root).T
    eig, vec = np.linalg.eigh(ref)
    sign = (vec * np.where(eig >= 0, 1, -1)) @ vec.conj().T
    return np.kron(bloch(signal), sign), values[0]


def damping(gamma):
    """Physical nonunital channel and its centered Bloch matrix."""
    a = sqrt(1-gamma)
    ops = (np.diag([1., a]), np.array([[0., sqrt(gamma)], [0., 0.]]))
    return [np.kron(k,I) for k in ops], np.diag([a,a,1-gamma])


def test_paired():
    rng = np.random.default_rng(1667)
    branches = [damping(x) for x in (.08,.45,.79,.96)]
    p = np.array([.28,.26,.24,.22])
    q = np.array([.6,.01,0.,.39])
    source = [np.outer(v, v.conj()) for v in
              (x/np.linalg.norm(x) for x in rng.normal(size=(4,2))+1j*rng.normal(size=(4,2)))]
    n = 0
    for r in (0,.03,.2,.5,.85,.99):
        scores = []
        for theta in circle:
            w = np.r_[2*r*theta, 1-r*r]/(1+r*r)
            rho, root = state(w, r)
            actual = baseline = model = 0.
            for i, (ks, T) in enumerate(branches):
                op, value = local_test(T, w, r, root)
                model += p[i]*value
                for inp, test in ((rho,op), (flip(rho),flip(op))):
                    marginal = np.trace(inp.reshape(2,2,2,2), axis1=0, axis2=2)
                    out = sum(k@inp@k.conj().T for k in ks)
                    actual += p[i]*np.trace(test@out).real/2
                    baseline += q[i]*np.trace(test@np.kron(source[i],marginal)).real/2
                    require(np.linalg.norm(test@test-np.eye(4)) < 1e-12)
            require(abs(baseline)<1e-12 and abs(actual-model)<1e-12)
            scores.append(actual)
            n += 1
        f = sum(pi*np.linalg.norm(T@np.diag([r,r,1])) for pi,(_,T) in zip(p,branches))
        require(np.mean(scores) >= f*(1-r*r)/(1+r*r)-1e-12)
        print(f"r={r:g}, model mean {np.mean(scores):.8f}, distance lower bound {np.mean(scores)/2:.8f}")
    print(n, "paired settings checked against nonunital channels and pure replacement states")


def lower(plus, trials, alpha=.05):
    """One-sided confidence lower bound with a fixed iid randomized design."""
    if not 0 < alpha < 1 or not isinstance(plus, int) or not isinstance(trials, int):
        raise ValueError("Use integer counts and a confidence error in (0,1).")
    if not trials > 0 or not 0 <= plus <= trials:
        raise ValueError("Need a positive trial count and a feasible success count.")
    return max(0., plus/trials-.5-sqrt(log(1/alpha)/(2*trials)))


if __name__ == "__main__":
    test_paired()
    require(.2377 < lower(7500,10000) < .2378)
    require(lower(0,1)==0)
    print(f"Illustrative lower bound for 7500 positive scores in 10000 trials: {lower(7500,10000):.8f}")
