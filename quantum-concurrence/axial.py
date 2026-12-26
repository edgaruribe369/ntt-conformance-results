"""Check the axial optimizer and the qubit effect argument using two-qubit matrices."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np
from math import sqrt

I, X, Y, Z = np.array([np.eye(2), [[0,1],[1,0]], [[0,-1j],[1j,0]], np.diag([1,-1])])
LOCAL = [np.kron(a,I) for a in [I,X,Y,Z]]
TOL = 1e-10


def check(value):
    if not value:
        raise ArithmeticError("numerical check failed")


def random_unitary(rng):
    noise = rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
    return np.linalg.qr(noise)[0]


def probe(c, rotation=I):
    r = sqrt(1-c*c)
    ket = np.kron(rotation,I)@np.array([sqrt((1+r)/2),0,0,sqrt((1-r)/2)])
    return np.outer(ket,ket.conj()), np.kron(I/2,(I+r*Z)/2)


def rows(s):
    t = (1-s)/2
    def row(z):
        return [(1+2*t+z)/4,(1-z)/4,(1-z)/4,(1-2*t+z)/4]
    return np.array([[.5,0,0,.5],row(s),row(-s)])


def outputs(probe_data, channels):
    pure, source = probe_data
    images = np.array([u@pure@u.conj().T for u in LOCAL])
    return np.einsum('ij,jkl->ikl', channels, images), source


def cost(actual, sim, data):
    images, source = data
    delta = actual[:,None,None]*images-sim[:,None,None]*source
    return np.abs(np.linalg.eigvalsh(delta)).sum()/2


def sample_saddle(rng, c, p, s, eps):
    h = lambda u: sqrt((1-c*c)*(s+u)**2+c*c*(1-s)**2)
    check(1-2*p >= p*(1-s)**2/h(0))
    u = min(eps/p,s)
    optimum = (1-2*p)/2+p*(s-u+h(u))/2
    law = np.array([1-2*p,p,p])
    sim = law+np.array([0,-p*u,p*u])
    matrix = rows(s)
    check(matrix.min()>-TOL and max(abs(matrix.sum(axis=1)-1))<TOL)
    axial = outputs(probe(c),matrix)
    check(abs(cost(law,sim,axial)-optimum)<TOL)
    for k in range(64):
        # Test other pure probes at the proposed source.
        trial = probe(c if k%2 else c*rng.random(), random_unitary(rng))
        check(cost(law,sim,outputs(trial,matrix)) < optimum+TOL)
        # Test other feasible flag assignments on the axial probe.
        delta = rng.dirichlet(np.ones(3))-law
        weight = min(1, 2*eps/np.abs(delta).sum())
        q = law+delta*weight*(1 if k%2 else rng.random())
        check(cost(law,q,axial)>optimum-TOL)
    return p*(s+h(0)-h(u))/2


def effects(rng):
    inertias = set()
    for _ in range(512):
        pure, src = probe(rng.uniform(.005,1),random_unitary(rng))
        row = rng.dirichlet(np.ones(4))
        image = sum(w*(u@pure@u.conj().T) for w,u in zip(row,LOCAL))
        vals, vecs = np.linalg.eigh(image-src)
        inertias.add(sum(vals>0))
        accept = vecs[:,vals>0]
        w = np.trace(accept.conj().T@src@accept).real
        check(.25-TOL <= w <= .75+TOL)
    check(inertias == {1,2,3})
    print("512 effect tests passed with all three nonsingular inertias")


def main():
    rng = np.random.default_rng(1414)
    check(abs(sample_saddle(rng,.2,.1,.1,.01)-.00194281607031)<TOL)
    count = 1
    for c in (.01,.05,.1,.2,.35,.7,1):
        p = c/4
        for s in (.001,.05,.2,1/3):
            for eps in (0,.2*p*s,p*s,1):
                sample_saddle(rng,c,p,s,eps)
                count += 1
    print(count, "axial evaluations passed")
    print(count*64,"other probes and", count*64,"other source laws checked")
    effects(rng)
    for c in (.1,.01,.001,.0001):
        ratio = sample_saddle(rng,c,c/4,c,c*c/4)/(c*c/4)
        check(abs(ratio-(1+sqrt(2)-sqrt(5))/2)<c)
        print(f"c={c:.4f} at budget c^2/4, gain / budget = {ratio:.8f}")
    print("Absolute tolerance:", TOL)


if __name__ == "__main__":
    main()
