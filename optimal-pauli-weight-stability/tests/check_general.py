# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent cubature check of the tensor-plane defect spectrum."""

from itertools import product
from math import sqrt, comb
import unittest
import numpy as np


def fourth_degree_rule(dim):
    axis_weight = 1 / (dim * (dim + 2))
    for axis in np.eye(dim):
        yield axis, axis_weight
        yield -axis, axis_weight
    vertex_weight = dim / ((dim + 2) * 2**dim)
    for signs in product((-1, 1), repeat=dim):
        yield np.array(signs) / sqrt(dim), vertex_weight


def frobenius_coordinates(a):
    diagonal = np.diag(a)
    upper = a[np.triu_indices(len(a), k=1)]
    return np.concatenate([diagonal, sqrt(2) * upper])


def averaged_operator(r, s):
    features = []
    for (u, wu), (v, wv) in product(fourth_degree_rule(r), fourth_degree_rule(s)):
        p = np.r_[np.r_[u, v] / sqrt(2), np.zeros(r*s)]
        q = np.r_[np.zeros(r + s), np.kron(v, u)]
        imbalance = np.outer(p, p) - np.outer(q, q)
        coupling = np.outer(p, q) + np.outer(q, p)
        features.append(sqrt(wu * wv) * frobenius_coordinates(imbalance))
        features.append(sqrt(wu * wv) * frobenius_coordinates(coupling))
    features = np.array(features)
    return features.T @ features


def expected_spectrum(r, s):
    dr = comb(r + 1, 2)
    ds = comb(s + 1, 2)
    kr = comb(r, 2)
    ks = comb(s, 2)
    mr, ms = (2 / (d * (d + 2)) for d in (r, s))
    channels = (
        (0, dr + ds + kr*ks + s*kr + r*ks),
        (1/(4*r) + 1/(4*s) + 1/(r*s), 1),
        (mr*(1/4 + 1/s), dr - 1),
        (ms*(1/4 + 1/r), ds - 1),
        (mr*ms, (dr - 1)*(ds - 1)),
        (1/(2*r*s), r*s),
        (1/(r*s), r+s),
        (mr/s, s*(dr - 1)),
        (ms/r, r*(ds - 1)),
    )
    return np.sort([value for value, multiplicity in channels for _ in range(multiplicity)])


class SpectrumTest(unittest.TestCase):
    def test_asymmetric_spheres_and_low_dimensional_limits(self):
        for r, s in [(1, 1), (1, 3), (2, 2), (2, 3), (3, 4)]:
            with self.subTest(r=r, s=s):
                measured = np.linalg.eigvalsh(averaged_operator(r, s))
                np.testing.assert_allclose(measured, expected_spectrum(r, s), atol=2e-14)


if __name__ == "__main__":
    unittest.main()
