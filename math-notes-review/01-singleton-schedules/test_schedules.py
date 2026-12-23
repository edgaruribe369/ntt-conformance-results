"""Run with python3 -B test_schedules.py. No third-party packages."""
from fractions import Fraction as Q
from itertools import product
from math import exp, inf, log
import unittest
from schedules import area_bounds, gain, grid, minimum, profile_grid


class ScheduleTests(unittest.TestCase):
    def test_area(self):
        lo, hi = area_bounds()
        self.assertLess(hi-lo, Q(1, 10**19))
        self.assertLess(Q("1.157694752682032"), lo)
        self.assertLess(hi, Q("1.157694752682033"))
        self.assertLess(Q(".863785551142301"), 1/hi)
        self.assertLess(1/lo, Q(".863785551142302"))
        for n in range(1, 40):
            left, right = area_bounds(n)
            self.assertLessEqual(left, lo)
            self.assertGreaterEqual(right, hi)

    def test_direct_enumeration(self):
        # Two factors, all outcomes on the active coordinates.
        probs = (Q(1, 3), Q(3, 5))
        for k in range(1, 6):
            failure = Q(0)
            for bits in product([0, 1], repeat=2*k):
                s, t = sum(bits[:k]), sum(bits[k:])
                if (1-s)*(1-t):
                    failure += (probs[0]**s * (1-probs[0])**(k-s)
                                * probs[1]**t * (1-probs[1])**(k-t))
            self.assertAlmostEqual(exp(-sum(gain(k, -log(1-p)) for p in probs)),
                                   float(failure), places=13)

    def test_endpoints(self):
        self.assertEqual(gain(1, inf), inf)
        for k in range(2, 11):
            self.assertEqual(gain(k, inf), 0.)
            self.assertEqual(gain(k, 0.), 0.)
        self.assertEqual(gain(1, 80.), 80.)

    def test_table(self):
        for n, L, bins, size, score in [(256, 4, 0, 53, 5.124524),
                                       (4096, 8, 0, 119, 9.238586),
                                       (4096, 8, 2, 282, 9.037689),
                                       (4096, 8, 4, 418, 14.656897)]:
            ts = profile_grid(n, L, bins) if bins else grid(n, L)
            value, k = minimum(n, ts, (lambda u: 1+u) if bins else (lambda u: 1))
            self.assertEqual((len(ts), k), (size, n))
            self.assertGreaterEqual(value, L)
            self.assertAlmostEqual(value, score, delta=5.1e-7)

    def test_single_intervals(self):
        for n in (7, 37, 256):
            for lower, upper in [(0, .5), (.5, 1), (.1, .9)]:
                ts = grid(n, 2.75, lower, upper, margin=2.)
                for k in range(1, n+1):
                    if n**lower <= k <= n**upper:
                        self.assertGreaterEqual(sum(gain(k, t) for t in ts), 2.75)


if __name__ == "__main__":
    unittest.main(verbosity=2)
