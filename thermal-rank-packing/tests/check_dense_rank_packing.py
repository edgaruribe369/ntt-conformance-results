"""Dense randomized checks of the fixed-measurement rank-packing inequality."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb
import unittest

import numpy as np


def spin_operators(N):
    j = N / 2
    diagonal = np.diag(j-np.arange(N+1))
    raise_op = np.diag(np.sqrt(np.arange(1,N+1)*np.arange(N,0,-1)), 1)
    return np.array([(raise_op+raise_op.T)/2,
                     (raise_op-raise_op.T)/(2j), diagonal])


def coherent_analysis(N):
    """Positive exact coherent cubature, then a basis completion for the PVM."""
    D = N+1
    budget = (N+2)//2
    nodes, weights = np.polynomial.legendre.leggauss(budget)
    rows = []
    occupation = np.arange(D)
    for node, weight in zip(nodes, weights):
        north = (1+node)/2
        profile = np.sqrt([comb(N,k)*north**(N-k)*(1-north)**k for k in range(D)])
        for a in range(D):
            phase = np.exp(-2j*np.pi*a*occupation/D)
            rows.append(np.sqrt(weight/2)*profile*phase)
    analysis = np.array(rows)
    np.testing.assert_allclose(analysis.conj().T @ analysis,np.eye(D), atol=2e-13)
    complete, _, _ = np.linalg.svd(analysis,full_matrices=True)
    return analysis, complete[:, D:]


def score_data(analysis, operators):
    D = len(operators[0])
    probability = np.sum(abs(analysis)**2,axis=1)/D
    derivative = 2*np.einsum("ui,aij,uj->ua",analysis,operators,analysis.conj()).real/D
    return probability, derivative


def fisher(probability, derivative):
    positive = probability > 1e-25
    assert not np.any(abs(derivative[~positive,:]) > 1e-14)
    return np.sum(np.sum(derivative[positive,:]**2,axis=1)/probability[positive])


def random_basis(rng, size):
    random = rng.standard_normal((size,size)) + 1j*rng.standard_normal((size,size))
    return np.linalg.qr(random)[0]


def spin_experiment(rng,N,K,r):
    D = N+1
    operators = spin_operators(N)
    good, complement = coherent_analysis(N)
    good_trace = fisher(*score_data(good,operators))
    assert abs(good_trace-N*N) < 1e-12
    k = (N+2)//2
    fallback_trace = fisher(*score_data(random_basis(rng,D),operators))
    sigma = np.sort(rng.dirichlet(np.ones(K)*rng.uniform(.1,3)))[::-1]
    useful = sigma[:r]
    recorded = sigma[r:K-(k-1)*r]
    filler = sigma[K-(k-1)*r:].copy()
    rng.shuffle(filler)
    filler = filler.reshape((r,k-1))
    observed_trace = sum(recorded)*fallback_trace
    for lane in range(r):
        basis = np.column_stack((good,complement@random_basis(rng,(k-1)*D)))
        np.testing.assert_allclose(basis.conj().T@basis,np.eye(k*D), atol=2e-13)
        weight = np.r_[useful[lane],filler[lane]]
        probability = np.zeros(k*D)
        derivative = np.zeros((k*D,3))
        for a, mass in enumerate(weight):
            p,g = score_data(basis[:,a*D:(a+1)*D],operators)
            probability += mass*p
            derivative += mass*g
        observed_trace += fisher(probability,derivative)
    modeled_penalty = sum(recorded)*(N*N-fallback_trace)+4*N*N*filler.sum()
    return N*N-observed_trace, modeled_penalty


class Checks(unittest.TestCase):
    def test_dense_pvm(self):
        rng = np.random.default_rng(40186)
        for N in range(2,9):
            k = (N+2)//2
            for K in (k, k+3, 4*k+2):
                for r in range(K//k+1):
                    for _ in range(3):
                        deficit, bound = spin_experiment(rng,N,K,r)
                        self.assertGreaterEqual(deficit, -1e-11)
                        self.assertLessEqual(deficit,bound+1e-11)


if __name__ == "__main__":
    unittest.main()
