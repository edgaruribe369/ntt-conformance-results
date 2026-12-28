"""Independent qutrit, Gaussian covariance, and score erasure checks."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import erf, exp, pi, sqrt
import sys
import unittest

import numpy as np


PAIRS = ((0, 1), (0, 2), (1, 2))


def qutrit_triples():
    def edge(i, j, imag=False):
        matrix = np.zeros((3, 3), complex)
        entry = -1j if imag else 1.
        matrix[i, j] = entry
        matrix[j, i] = entry.conjugate()
        return sqrt(3/2) * matrix

    central = np.diag([1., 1., -2.]) / sqrt(2)
    return (
        np.array([edge(0, 1), edge(0, 1, imag=True), central]),
        np.array([edge(0, 1), edge(0, 2), edge(1, 2)]),
    )


def gram(operators):
    dimension = operators.shape[1]
    return np.einsum("aij,bji->ab", operators, operators).real / dimension


def bracket_gram(operators):
    commutators = np.array([
        -1j * (operators[i] @ operators[j] - operators[j] @ operators[i])
        for i, j in PAIRS
    ])
    return gram(commutators)


def skew(entries):
    result = np.zeros((3, 3))
    for (i, j), value in zip(PAIRS, entries):
        result[i, j] = value
        result[j, i] = -value
    return result


def covariance_witness(weight, commutator):
    """Construct a real covariance and a dual certificate in weighted coordinates."""
    eig, axes = np.linalg.eigh(weight)
    root = (axes * np.sqrt(eig)) @ axes.T
    inverse_root = (axes / np.sqrt(eig)) @ axes.T
    weighted = root @ commutator @ root
    _, singular, right = np.linalg.svd(weighted)
    absolute = (right.T * singular) @ right
    covariance = inverse_root @ absolute @ inverse_root / 2

    signed, vectors = np.linalg.eigh(1j * weighted)
    cutoff = 100 * np.finfo(float).eps * max(1., np.max(np.abs(signed)))
    sign_values = np.where(np.abs(signed) > cutoff, np.sign(signed), 0.)
    sign = (vectors * sign_values) @ vectors.conj().T
    dual = (np.eye(len(weight)) - sign) / 2
    return covariance, dual, weighted, np.sum(singular) / 2


def radial_mean(dimension):
    """Mean radius of a standard normal in one or three dimensions."""
    nodes, weights = np.polynomial.legendre.leggauss(96)
    radius = 6 * (nodes + 1)
    radial_density = sqrt(2/pi) * radius ** (dimension - 1) * np.exp(-radius**2/2)
    return float(6 * weights @ (radius * radial_density))


def half_normal_support(variance):
    return radial_mean(1) * sqrt(variance)


def normal_quantizer_moment(cut_count, radius):
    """Retained second moment after grouping a standard Gaussian into intervals."""
    cuts = [-float("inf"), *np.linspace(-radius, radius, cut_count), float("inf")]

    def cdf(x):
        return (1 + erf(x / sqrt(2))) / 2

    def density(x):
        return exp(-x*x/2) / sqrt(2*pi)

    moment = 0.
    for left, right in zip(cuts[:-1], cuts[1:]):
        mass = cdf(right) - cdf(left)
        first_moment = density(left) - density(right)
        moment += first_moment ** 2 / mass
    return moment


class GaussianRegionChecks(unittest.TestCase):
    def test_exact_qutrit_brackets(self):
        first, second = qutrit_triples()
        for triple in (first, second):
            np.testing.assert_allclose(gram(triple), np.eye(3), atol=3e-15)
            np.testing.assert_allclose(triple, triple.conj().transpose(0, 2, 1))
            np.testing.assert_allclose(np.trace(triple, axis1=1, axis2=2), 0)
        np.testing.assert_allclose(bracket_gram(first), np.diag([6., 0., 0.]))
        np.testing.assert_allclose(bracket_gram(second), 1.5 * np.eye(3))

    def test_gaussian_support_and_incomparable_regions(self):
        first, second = (bracket_gram(triple) for triple in qutrit_triples())
        c = sqrt(3/pi)
        self.assertAlmostEqual(radial_mean(1) * sqrt(first[0, 0]), 2*c)
        self.assertAlmostEqual(radial_mean(3) * sqrt(second[0, 0]), 2*c)
        first_witness = np.diag([c, c, 0.])
        second_witness = np.eye(3) * (2*c/3)
        weight_first = np.diag([1., 1., 0.])
        weight_second = np.diag([0., 1., 4.])
        first_bound = half_normal_support(first[0, 0])
        second_bound = 2 * half_normal_support(second[2, 2])
        self.assertLess(np.trace(weight_first @ second_witness), first_bound)
        self.assertLess(np.trace(weight_second @ first_witness), second_bound)

    def test_primal_and_dual_covariance_witnesses(self):
        generator = np.random.default_rng(2538)
        for dimension in (2, 3, 4, 7):
            for _ in range(7):
                base = generator.normal(size=(dimension, dimension))
                weight = base @ base.T + .3 * np.eye(dimension)
                base = generator.normal(size=(dimension, dimension))
                commutator = base - base.T
                covariance, dual, weighted, optimum = covariance_witness(weight, commutator)
                self.assertGreaterEqual(
                    np.linalg.eigvalsh(covariance + 1j*commutator/2)[0], -2e-13)
                self.assertGreaterEqual(np.linalg.eigvalsh(dual)[0], -2e-13)
                np.testing.assert_allclose(dual.real, np.eye(dimension)/2, atol=3e-14)
                self.assertAlmostEqual(-np.trace(dual @ (1j*weighted)).real, optimum)
                self.assertAlmostEqual(np.trace(weight @ covariance), optimum)

    def test_projected_score_quantization(self):
        moments = [normal_quantizer_moment(cut_count, 5)
                   for cut_count in (9, 33, 129)]
        self.assertLess(moments[0], moments[1])
        self.assertLess(moments[1], moments[2])
        self.assertLess(moments[2], 1.)
        self.assertGreater(moments[2], .999)
        axis = np.array([1., 2., 3.]) / sqrt(14)
        # Independent projected Gaussian coordinates each retain the same moment.
        perpendicular = np.eye(3) - np.outer(axis, axis)
        retained = moments[2] * perpendicular
        np.testing.assert_allclose(retained @ axis, np.zeros(3), atol=2e-16)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(retained), [0., moments[2], moments[2]], atol=5e-16)


def print_examples():
    c = sqrt(3/pi)
    first, second = (bracket_gram(triple) for triple in qutrit_triples())
    print(f"c={c:.10f}; C(I) for both triples={2*c:.10f}")
    print(f"A commutator covariance diagonal={first.diagonal()}")
    print(f"B commutator covariance diagonal={second.diagonal()}")
    print(f"A witness tested against B at W=(0,1,4): {c:.10f} < {2*c:.10f}")
    print(f"B witness tested against A at W=(1,1,0): {4*c/3:.10f} < {2*c:.10f}")
    for count in (9, 33, 129):
        print(f"Gaussian retained moment per kept coordinate, {count} cuts: "
              f"{normal_quantizer_moment(count, 5):.10f}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--examples"]:
        print_examples()
    else:
        unittest.main()
