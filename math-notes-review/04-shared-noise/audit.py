"""Independent finite-cube checks for the shared-noise paper.

Run with python3 -B audit.py -v. A zero bit represents a +1 input.
Each law is a tuple of (retention probability, probability mass) pairs.
All computations use integers and exact rational numbers.
"""

import unittest
from fractions import Fraction as Q
from functools import cache
from math import prod


CASES = ((2, 1), (3, 1), (2, 2), (3, 2), (2, 4))
INTERIOR = ((Q(1, 8), Q(1, 2)), (Q(1, 2), Q(1, 3)), (Q(7, 8), Q(1, 6)))


def mean(law, function):
    return sum(p * function(t) for t, p in law)


def B(d, t):
    return 1 + Q(2, 2**d) * ((1 + t)**d - 2)


def blocks(x, d, m):
    return ((x >> (d * i)) & (2**d - 1) for i in range(m))


def sign(x, d, m):
    return (-1)**sum(b == 0 for b in blocks(x, d, m))


def witness(x, d, m):
    return prod(2 - 2**d * (b == 0) for b in blocks(x, d, m))


def parity(x, s):
    return (-1)**((x & s).bit_count())


def inner(u, v):
    return Q(sum(a * b for a, b in zip(u, v, strict=True)), len(u))


@cache
def walsh(values):
    """Direct averages against every parity, without a transform library."""
    return tuple(inner(values, (parity(x, s) for x in range(len(values))))
                 for s in range(len(values)))


def norm(values):
    return sum(map(abs, walsh(values)))


def flip_probability(z, n, law):
    # A refreshed bit disagrees with its original value half the time.
    k = z.bit_count()
    return mean(law, lambda t: ((1 - t) / 2)**k * ((1 + t) / 2)**(n - k))


class SharedNoiseAudit(unittest.TestCase):
    def enumerate_signs(self, d, m, law, *, shared=True):
        """Enumerate all output words y = x XOR z for every input x."""
        n = d * m
        self.assertLessEqual(n, 8)
        cube = range(2**n)
        if shared:
            weights = [flip_probability(z, n, law) for z in cube]
        else:
            one = [flip_probability(z, d, law) for z in range(2**d)]
            weights = [prod(one[b] for b in blocks(z, d, m)) for z in cube]
        self.assertEqual(sum(weights), 1)
        self.assertGreaterEqual(min(weights), 0)
        signs = [sign(y, d, m) for y in cube]
        # This computes P(output = +1) first, independently of any spectra.
        positive = [sum((weights[x ^ y] for y in cube if signs[y] == 1), Q(0))
                    for x in cube]
        return tuple(2 * p - 1 for p in positive)

    def test_conditional_output_and_walsh_coefficients(self):
        for d, m in CASES:
            f = tuple(sign(x, d, m) for x in range(2**(d * m)))
            self.assertEqual(f[0], (-1)**m)
            for t in (Q(0), Q(1, 4), Q(2, 3), Q(1)):
                with self.subTest(d=d, m=m, t=t):
                    g = self.enumerate_signs(d, m, ((t, Q(1)),))
                    if t == 1:
                        self.assertEqual(g, f)
                    if t == 0:
                        self.assertEqual(set(g), {(1 - Q(2, 2**d))**m})
                    expected = tuple(c * t**s.bit_count()
                                     for s, c in enumerate(walsh(f)))
                    self.assertEqual(walsh(g), expected)
                    self.assertEqual(norm(g), B(d, t)**m)

    def test_shared_and_independent_blocks(self):
        for d, m in CASES:
            with self.subTest(d=d, m=m):
                shared = self.enumerate_signs(d, m, INTERIOR)
                separate = self.enumerate_signs(d, m, INTERIOR, shared=False)
                self.assertEqual(norm(shared), mean(INTERIOR, lambda t: B(d, t)**m))
                self.assertEqual(norm(separate), mean(INTERIOR, lambda t: B(d, t))**m)
                if m == 1:
                    self.assertEqual(shared, separate)
                else:
                    self.assertGreater(norm(shared), norm(separate))

        # Equal block marginals can put the two models on opposite sides of 1.
        law = ((Q(0), Q(3, 4)), (Q(1), Q(1, 4)))
        self.assertEqual(norm(self.enumerate_signs(2, 2, law)), Q(19, 16))
        self.assertEqual(norm(self.enumerate_signs(2, 2, law, shared=False)), Q(49, 64))

    def test_exact_distance_primal_and_dual(self):
        for d, m in CASES:
            cube = range(2**(d * m))
            f = tuple(sign(x, d, m) for x in cube)
            D = tuple(witness(x, d, m) for x in cube)
            scale = B(d, Q(1))**m
            self.assertEqual(Q(sum(map(abs, D)), len(D)), scale)
            self.assertEqual(inner(D, f), scale)
            # Every signed parity pairs with D at most 1, hence so does its hull.
            self.assertTrue(all(abs(c) == 1 for c in walsh(D)))
            for a in (Q(0), Q(1, 2*d)):
                self.assertLessEqual((1 + a)**d, 2)
                low = B(d, a)**m
                crossing = (1 - low) / (scale - low)
                for p in (Q(0), crossing / 2, crossing, Q(1, 4),
                          (1 + crossing) / 2, Q(1)):
                    with self.subTest(d=d, m=m, a=a, p=p):
                        law = ((a, 1 - p), (Q(1), p))
                        g = self.enumerate_signs(d, m, law)
                        N = mean(law, lambda t: B(d, t)**m)
                        self.assertEqual(inner(D, g), N)
                        self.assertEqual(norm(g), N)
                        distance = max(Q(0), N - 1) / scale
                        self.assertLessEqual(distance, p)
                        h = tuple(y - distance * s for y, s in zip(g, f))
                        # Unused spectral mass can be split between +1 and -1.
                        self.assertLessEqual(norm(h), 1)
                        self.assertEqual(max(abs(x - y) for x, y in zip(g, h)), distance)
                        self.assertEqual(distance, max(Q(0), inner(D, g) - 1) / scale)
                        if p >= crossing:
                            self.assertEqual(inner(D, h), 1)

    def test_two_moment_extremizers(self):
        for law in (INTERIOR, ((Q(2, 5), Q(1)),), ((Q(0), Q(3, 5)), (Q(1), Q(2, 5)))):
            mu = mean(law, lambda t: t)
            var = mean(law, lambda t: (t - mu)**2)
            b = mu + var / mu
            a = mu - var / (1 - mu)
            lower = ((Q(0), 1 - mu / b), (b, mu / b))
            upper = ((a, (1 - mu) / (1 - a)), (Q(1), (mu - a) / (1 - a)))
            for candidate in (lower, upper):
                self.assertTrue(all(0 <= t <= 1 and p >= 0 for t, p in candidate))
                self.assertEqual(sum(p for _, p in candidate), 1)
                self.assertEqual(mean(candidate, lambda t: t), mu)
                self.assertEqual(mean(candidate, lambda t: (t - mu)**2), var)
            for d, m in CASES:
                with self.subTest(d=d, m=m, mu=mu, var=var):
                    lo, mid, hi = (norm(self.enumerate_signs(d, m, candidate))
                                   for candidate in (lower, law, upper))
                    self.assertEqual(lo, mean(lower, lambda t: B(d, t)**m))
                    self.assertEqual(hi, mean(upper, lambda t: B(d, t)**m))
                    if law == INTERIOR and d * m > 2:
                        self.assertLess(lo, mid)
                        self.assertLess(mid, hi)
                    else:
                        self.assertEqual(lo, mid)
                        self.assertEqual(mid, hi)


if __name__ == "__main__":
    unittest.main()
