# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact certificates and independent numerical checks for the qutrit optima."""
import math
import unittest
from fractions import Fraction as F
from itertools import product

import numpy as np
from scipy.optimize import minimize


PAPER_PAIRS = ((0, 1), (1, 2), (2, 0))


def horodecki_prediction(alpha):
    h = (alpha - 3) / 2
    if h == 0:
        return 0.0, 0.0
    remainder_fraction = max((alpha - 2) * h, h * (1 + 1 / math.sqrt(3)))
    trace = 3 * (3 * remainder_fraction + h * h / (remainder_fraction - h))
    return remainder_fraction, trace


def solve_with_product_ratios(p, forward, backward):
    """Optimize the raw remainder trace with explicit product-vector ratios.

    The unknowns are r, the two residual populations per unordered pair,
    and two log potentials. Fixing the third potential to zero removes a
    common offset. The constraints do not use cyclic averaging or a formula
    for the optimal pair split.
    """
    p = np.asarray(p, dtype=float)
    forward = np.asarray(forward, dtype=float)
    backward = np.asarray(backward, dtype=float)
    backward_weights = np.roll(p, -1)

    def objective(v):
        r, x, y = v[0], v[1:4], v[4:7]
        return r * p.sum() + p @ x + backward_weights @ y

    def constraints(v):
        r, x, y = v[0], v[1:4], v[4:7]
        z = np.r_[v[7:9], 0]
        ratios = np.exp(np.roll(z, -1) - z)
        return np.r_[x * y - r**2,
                     forward - x - (1 - r) * ratios,
                     backward - y - (1 - r) / ratios]

    bounds = [(0, 1), *zip(np.zeros(3), forward),
              *zip(np.zeros(3), backward), (-6, 6), (-6, 6)]
    solutions = []
    for t in (0.001, 0.01, 0.05):
        initial = np.r_[1 - t, np.maximum(0, forward - t),
                        np.maximum(0, backward - t), 0, 0]
        result = minimize(objective, initial, method="SLSQP", bounds=bounds,
                          constraints={"type": "ineq", "fun": constraints},
                          options={"ftol": 5e-12, "maxiter": 450})
        if constraints(result.x).min() >= -5e-8:
            solutions.append(result)
    if not solutions:
        raise AssertionError("No feasible numerical solution")
    best = min(solutions, key=lambda trial: trial.fun)
    return best.x[0], best.fun


class Tests(unittest.TestCase):
    def test_horodecki_across_transition(self):
        transition = 3 + 1 / math.sqrt(3)
        for alpha in (3.02, 3.1, 3.3, 3.5, transition, 3.7, 3.9, 3.99):
            with self.subTest(alpha=alpha):
                r, trace = solve_with_product_ratios(
                    [1, 1, 1], [alpha / 2] * 3, [(5 - alpha) / 2] * 3
                )
                expected_r, expected_trace = horodecki_prediction(alpha)
                self.assertAlmostEqual(expected_r, r, places=6)
                self.assertAlmostEqual(expected_trace, trace, places=6)

    def test_horodecki_endpoint_exact(self):
        alpha = F(4)
        h = (alpha - 3) / 2
        r_min = (alpha - 2) * h
        self.assertEqual(r_min, 1)
        x, y = r_min**2 / (r_min - h), r_min - h
        self.assertEqual((x, y), (2, F(1, 2)))
        self.assertEqual(x * y, r_min**2)
        self.assertEqual(3 * (r_min + x + y), F(21, 2))

    def test_upper_clamp(self):
        r, trace = solve_with_product_ratios([1, 1, 1], [4] * 3, [1 / 3] * 3)
        self.assertAlmostEqual(r, 1, places=6)
        self.assertAlmostEqual(trace, 13, places=6)
        self.assertEqual(F(16 - 13, 16), F(3, 16))

    def test_exact_dual_certificate(self):
        a, b = F(15, 8), F(5, 8)
        r, x, y = F(21, 32), F(49, 32), F(9, 32)
        yf, yr, cross = F(27, 16), F(147, 16), -F(63, 16)
        self.assertEqual(yf * yr, cross**2)
        self.assertGreaterEqual(min(yf, yr), 1)
        self.assertEqual(yf + yr + 2 * cross, 3)
        self.assertEqual(yf * x + yr * y + 2 * cross * r, 0)
        self.assertEqual(a - x, 1 - r)
        self.assertEqual(b - y, 1 - r)
        value = (yf * a + yr * b + 2 * cross) / (1 + a + b)
        self.assertEqual(value, F(33, 112))
        self.assertEqual(value**2, F(1089, 12544))

    def test_asymmetric_exact_certificate(self):
        p = (1, 2, 3)
        q = (F(3, 2), F(2), F(5, 2))
        r = F(1, 2)
        B = F(71, 4)
        lambdas = (F(14), F(17, 4), F(0))
        coefficients = tuple(pi + li for pi, li in zip(p, lambdas))
        self.assertLess(sum(2 / (qi + 1) for qi in q), 3)
        for (i, j), qi, ai, li in zip(PAPER_PAIRS, q, coefficients, lambdas):
            self.assertEqual(ai - li, p[i])
            self.assertEqual(qi**2 * ai - li - B, p[j])
            self.assertGreaterEqual(li, 0)
            self.assertGreater(qi, 1)
        slope = sum(p) + sum(2 * qi * ai - 2 * li
                             for qi, ai, li in zip(q, coefficients, lambdas)) - 3 * B
        self.assertEqual(slope, F(5, 4))

        x = tuple(r * qi for qi in q)
        y = tuple(r / qi for qi in q)
        forward = tuple(xi + 1 - r for xi in x)
        backward = tuple(yi + 1 - r for yi in y)
        self.assertTrue(all(xi * yi == r**2 for xi, yi in zip(x, y)))
        self.assertTrue(all(a * b > 1 for a, b in zip(forward, backward)))
        self.assertLess(math.prod(backward), 1)
        raw_trace = sum(p) + sum(p[i] * a + p[j] * b
                                 for (i, j), a, b in zip(PAPER_PAIRS, forward, backward))
        remainder_trace = r * sum(p) + sum(
            p[i] * xi + p[j] * yi for (i, j), xi, yi in zip(PAPER_PAIRS, x, y)
        )
        self.assertEqual(raw_trace, F(1207, 60))
        self.assertEqual(remainder_trace, F(667, 60))
        self.assertEqual((raw_trace - remainder_trace) / raw_trace, F(540, 1207))
        numeric_r, numeric_trace = solve_with_product_ratios(p, forward, backward)
        self.assertAlmostEqual(numeric_r, float(r), places=6)
        self.assertAlmostEqual(numeric_trace, float(remainder_trace), places=6)

    def test_distinct_optima_without_twirling(self):
        p = np.array([1., 2., 3.])
        r = t = 0.5
        q = np.array([1.5, 2., 2.5])
        coefficient = 0.1 + 0.05j
        state = np.zeros((9, 9))
        matched = [0, 4, 8]
        state[np.ix_(matched, matched)] = np.outer(np.sqrt(p), np.sqrt(p))
        for (i, j), qi in zip(PAPER_PAIRS, q):
            state[3 * i + j, 3 * i + j] = p[i] * (t + r * qi)
            state[3 * j + i, 3 * j + i] = p[j] * (t + r / qi)

        def phase_ensemble(c):
            sep = np.zeros((9, 9), dtype=complex)
            for grid in product(range(5), repeat=3):
                phases = 2 * np.pi * np.array(grid) / 5
                relative_phase = phases[0] - phases[1]
                density = 1 + 2 * np.real(c * np.exp(-2j * relative_phase))
                self.assertGreaterEqual(density, 0)
                phases = np.exp(1j * phases)
                vector = np.kron(np.sqrt(t * p) * phases, phases.conj())
                sep += (density / 125) * np.outer(vector, vector.conj())
            return sep

        invariant = phase_ensemble(0)
        perturbed = phase_ensemble(coefficient)
        expected = np.zeros((9, 9), dtype=complex)
        expected[1, 3] = t * math.sqrt(2) * coefficient
        expected[3, 1] = expected[1, 3].conjugate()
        np.testing.assert_allclose(perturbed - invariant, expected, atol=1e-12)
        self.assertAlmostEqual(np.trace(perturbed).real, 9)
        remainder = state - perturbed
        partial_transpose = remainder.reshape(3, 3, 3, 3).transpose(0, 3, 2, 1)
        self.assertGreaterEqual(np.linalg.eigvalsh(remainder).min(), -1e-12)
        self.assertGreaterEqual(np.linalg.eigvalsh(partial_transpose.reshape(9, 9)).min(), -1e-12)


if __name__ == "__main__":
    unittest.main()
