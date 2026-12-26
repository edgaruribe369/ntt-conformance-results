"""Support-only relaxation measured from the two Schmidt spaces of each cut."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import cos, pi, sin, sqrt
import numpy as np


def require(ok):
    if not ok:
        raise ArithmeticError("Support relaxation check failed")


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-10, rtol=0)


def test(n):
    N = 2**n
    u = np.zeros(N)
    u[2**np.arange(n)] = 1/sqrt(n)
    labels = np.arange(N).reshape((2,)*n)
    maps = []
    bases = []
    for i in range(n):
        ids = np.moveaxis(labels, (i,(i+1)%n), (0,1)).reshape(4,-1)
        maps.append(ids)
        left, sigma, right = np.linalg.svd(u[ids], full_matrices=False)
        require(sum(sigma > 1e-11) == 2)
        # Columns span ker(rho_pair) tensor ran(rho_outside) in physical order.
        block = np.empty((N,4))
        block[ids.ravel()] = np.kron(left[:,2:], right[:2].T)
        close(block.T@block, np.eye(4))
        close(block.T@u, np.zeros(4))
        bases.append(block)
    E = np.column_stack(bases)
    G = E.T@E
    for i in range(n):
        for j in range(i+2, min(n, i+n-1)):
            close(bases[i].T@bases[j], np.zeros((4,4)))
    # Check the entire Gram spectrum, including null directions.
    expected = []
    for k in range(n):
        t = cos(2*pi*k/n)
        b = sqrt(t*t+8*(1-t*t)/(n-2))
        expected.extend((1-t, 1+2*t/(n-2), 1+(b-t)/2, 1-(b+t)/2))
    values, vectors = np.linalg.eigh(G)
    close(values, sorted(expected))
    if n <= 8:
        # Directly add each full projector as a second computation.
        summed = sum(F@F.T for F in bases)
        close(np.linalg.eigvalsh(summed), np.r_[np.zeros(N-4*n), values])

    gamma = cos(pi/n) if n%2 else 1.
    top = 1+(gamma+sqrt(gamma**2+8*(1-gamma**2)/(n-2)))/2
    close(values[-1], top)
    require((top > 2+1e-10) if n==5 else
            (top < 2-1e-10) if n%2 else abs(top-2)<1e-10)

    # Select a complex cyclic eigenvector within the top eigenspace.
    v = E@vectors[:,-1]
    phase = np.exp(2j*pi*(n//2)/n)
    shifted = np.moveaxis(labels, 0, -1).ravel()
    witness = np.zeros(N, complex)
    for k in range(n):
        witness += (phase**k)*v
        v = v[shifted]
    require(np.linalg.norm(witness)>1e-8)
    witness /= np.linalg.norm(witness)
    close(witness[shifted], witness/phase)
    close(np.vdot(u,witness), 0.)
    projections = np.array([F@(F.T@witness) for F in bases])
    close(np.linalg.norm(projections,axis=1), np.full(n,sqrt(top/n)))
    close(projections.sum(axis=0), top*witness)
    e = projections/sqrt(top/n)
    score = np.linalg.norm(e.sum(axis=0))/n
    close(score, sqrt(top/n))
    print(f"n={n}: nR_n^2 = {top:.10f}, R_n = {score:.10f}")

    if n==5:
        # Unit norm after a local contraction forces the outside density
        # matrix to be unchanged. Probe just its vacuum probability.
        p = 2*sin(pi/5)**2/3
        outside_vac = p/(p+(top-1)**2)
        for i, ids in enumerate(maps):
            close(np.linalg.norm(e[i][ids[:,0]])**2, outside_vac)
            close(np.linalg.norm(u[ids[:,0]])**2, 2/5)
        physical = sqrt((1+(3*gamma+4*sin(pi/5))/5)/5)
        require(outside_vac < 2/5 and score > sqrt(2/5) > physical)
        print(f"Outside vacuum probability for the five projections: {outside_vac:.10f}")


if __name__ == "__main__":
    for n in range(5,12):
        test(n)
