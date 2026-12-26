"""Local checks for flagged qubit channels, using NumPy and SciPy.

Each channel uses an isometry drawn by complex Gaussian QR. The actual output
is always computed by Kraus operators. The comparison uses signed singular
values of the Bloch matrix. No channel fitting or SDP solver is used.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np
from scipy.spatial.transform import Rotation

I = np.eye(2, dtype=complex)
P = np.array([I, [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
SIGN = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
BELL = I.reshape(4)/np.sqrt(2)
TOL = 1e-10
SEED = 20261226


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def equal(x, y, name):
    check(np.allclose(x, y, atol=TOL, rtol=0), name)


def tn(matrix):
    return np.abs(np.linalg.eigvalsh(matrix)).sum()


def gaussian(rng, shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def density(rng):
    a = gaussian(rng, (2, 2))
    rho = a @ a.conj().T
    return rho/np.trace(rho)


def kraus(rng, rank):
    a = gaussian(rng, (rank*2, 2))
    return np.linalg.qr(a)[0].reshape(rank, 2, 2)


def apply(k, rho):
    return sum(a @ rho @ a.conj().T for a in k)


def output(k, probe):
    return apply([np.kron(a, I) for a in k], np.outer(probe, probe.conj()))


def lift(rot):
    """Proper rotation of Bloch vectors to SU(2)."""
    x, y, z, w = Rotation.from_matrix(rot).as_quat()
    return w*I - 1j*(x*P[1]+y*P[2]+z*P[3])


def examine(k):
    equal(sum(a.conj().T @ a for a in k), I, 'trace preservation')
    t = np.array([[np.trace(x @ apply(k, y)).real/2 for y in P[1:]]
                  for x in P[1:]])
    left, d, right = np.linalg.svd(t)
    if np.linalg.det(left) < 0:
        left[:, -1] *= -1
        d[-1] *= -1
    if np.linalg.det(right) < 0:
        right[-1, :] *= -1
        d[-1] *= -1
    lam = (1+SIGN @ d)/4
    check(lam.min() >= -TOL, 'negative weight')
    equal(lam.sum(), 1, 'weight normalization')
    unitaries = [lift(left) @ s @ lift(right) for s in P]
    basis = np.column_stack([np.kron(u, I) @ BELL for u in unitaries])
    equal(basis.conj().T @ basis, np.eye(4), 'basis')
    J = output(k, BELL)
    mean = apply(k, I/2)
    offset = np.kron(mean-I/2, I/2)
    equal((basis.conj().T @ J @ basis).diagonal(), lam, 'Bell probabilities')
    equal(J-offset, (basis*lam) @ basis.conj().T, 'centered Choi matrix')
    # An independent diamond upper certificate for the matched map:
    # partial trace of |unnormalized Choi| bounds all probes by its top eigenvalue.
    H = 2*(J-np.kron(mean, I/2))
    values, vectors = np.linalg.eigh(H)
    modulus = (vectors*np.abs(values)) @ vectors.conj().T
    partial = np.trace(modulus.reshape(2, 2, 2, 2), axis1=0, axis2=2)
    equal(partial, I*tn(H/2), 'matched upper and Bell lower')
    equal(tn(H/2), np.abs(lam-.25).sum(), 'matched branch distance')
    return J, mean, basis, lam


def damping_example():
    """Amplitude damping with probability 3/4, q_i/p_i=1/2.

    For simulator entry a=omega[0,0], pinching the Bell-probe difference
    into {00,11}, {01}, {10} gives norm x + sqrt(x^2+1/4), x=5/8-a/2.
    It is minimized at a=1. Normalize by the true branch mass here.
    """
    k = np.array([[[1, 0], [0, .5]], [[0, np.sqrt(.75)], [0, 0]]])
    J, mean, _, lam = examine(k)
    lower = np.abs(lam-.125).sum()
    equal(lower, 5/8, 'centered damping bound')
    best = (1+np.sqrt(17))/8
    for a in np.linspace(0, 1, 101):
        # Pure replacements with coherences make pinching nontrivial.
        b = np.sqrt(a*(1-a))
        H = J-.5*np.kron(np.array([[a, b], [b, 1-a]]), I/2)
        pinched = tn(H[np.ix_([0, 3], [0, 3])])+abs(H[1, 1])+abs(H[2, 2])
        x = 5/8-a/2
        equal(pinched, x+np.sqrt(x*x+.25), 'pinched damping norm')
        check(tn(H)+TOL >= pinched >= best-TOL, 'pinching lower bound')
    equal(tn(H), best, 'damping Bell optimum at a=1')
    check(best > lower+TOL, 'strict Bell gap')
    print(f'Damping branch at q/p=1/2, trace norm per actual mass: '
          f'centered {lower:.10f}, optimal Bell-probe norm {best:.10f}')


def main():
    rng = np.random.default_rng(SEED)
    ensembles, probes = 64, 12
    for _ in range(ensembles):
        ks = [kraus(rng, rank) for rank in (2, 3, 4)]
        data = [examine(k) for k in ks]
        lam = np.array([row[3] for row in data])
        p = rng.dirichlet(np.ones(3))
        means = [row[1] for row in data]
        check(all(tn(mean-I/2) > TOL for mean in means), 'nonunital sample')
        d0 = np.abs(p[:, None]*(lam-.25)).sum()/2
        for psi in [BELL] + [gaussian(rng, 4) for _ in range(probes)]:
            psi = psi/np.linalg.norm(psi)
            reduced = psi.reshape(2, 2).T @ psi.reshape(2, 2).conj()
            value = sum(pi*tn(output(k, psi)-np.kron(m, reduced))
                        for pi, k, m in zip(p, ks, means))/2
            check(value <= d0+TOL, 'matched probe upper bound')
            if np.allclose(psi, BELL, atol=TOL, rtol=0):
                equal(value, d0, 'common Bell probe')
        for q in [p, *np.eye(3), *rng.dirichlet(np.ones(3), size=6)]:
            lower = np.abs(p[:, None]*lam-q[:, None]/4).sum()/2
            e = np.abs(p-q).sum()/2
            check(d0-lower <= min(e/2, .125)+TOL, 'qubit gain bound')
            actual = 0.
            for pi, qi, (J, _, basis, row) in zip(p, q, data):
                H = pi*J-qi*np.kron(density(rng), I/2)
                equal((basis.conj().T @ H @ basis).diagonal(),
                      pi*row-qi/4, 'Bell readout of difference')
                actual += tn(H)/2
            check(actual+TOL >= lower, 'Bell lower bound')
    print(f'seed {SEED}, absolute tolerance {TOL:g}')
    print(f'{3*ensembles} nonunital qubit channels, Kraus ranks 2, 3, 4')
    print(f'{ensembles} three-flag matched Bell equalities')
    print(f'{ensembles*probes} additional matched random pure probe checks')
    print(f'{ensembles*10} fixed-law comparisons, including zero replacement weights')
    damping_example()
    print('PASS: signed SVD, Choi reconstruction, Bell probabilities,')
    print('matched trace-norm certificate, fixed-law lower bound and qubit gain bound.')


if __name__ == '__main__':
    main()
