"""Small exact checks: enumerate inputs and propagate the full coverage state."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import unittest

from collector import Collector, coupons, fixed_power, rounded_bias


def active(bits):
    """Read the linear tests themselves, without the private-event formula."""
    pairs = list(zip(bits[::2], bits[1::2]))
    fired = [i+1 for i, (x,y) in enumerate(pairs) if x+y == 1]
    if sum(x-y for x,y in pairs) == 0:
        fired.append(0)
    return fired


def enumerate_probs(biases):
    """The two bits in pair i independently have success probability biases[i]."""
    result = [Q(0)] * (len(biases)+1)
    for bits in product((0,1), repeat=2*len(biases)):
        fired = active(bits)
        if not fired:
            raise AssertionError("Uncovered vertex")
        # A stuck-off fault changes the OR iff the named test is the only hit.
        detected = [i for i in range(len(result)) if not any(j != i for j in fired)]
        if detected:
            if len(detected) != 1:
                raise AssertionError("Two private events in one vector")
            mass = prod((p if bits[k] else 1-p)
                        for k,p in enumerate(b for b in biases for _ in range(2)))
            result[detected[0]] += mass
    return tuple(result)


def markov(masses, steps):
    """Exact bit-mask DP for the law of coverage by a fixed number of trials."""
    idle = 1 - sum(masses)
    assert idle >= 0
    state = [Q(1)] + [Q(0)] * ((1 << len(masses))-1)
    yield state[-1]
    for _ in range(steps):
        new = [x * idle for x in state]
        for mask, probability in enumerate(state):
            for i, p in enumerate(masses):
                new[mask | (1 << i)] += p*probability
        state = new
        assert sum(state) == 1
        yield state[-1]


def expected(masses):
    """Solve first-step equations backwards over all subsets of seen coupons."""
    known = [Q(0)] * (1 << len(masses))
    for mask in range(len(known)-2, -1, -1):
        unobserved = [(1 << i, p) for i, p in enumerate(masses) if not (1 << i) & mask]
        known[mask] = (1+sum(p*known[mask|b] for b,p in unobserved))/sum(
            p for b,p in unobserved)
    return known[0]


class Checks(unittest.TestCase):
    def test_cube(self):
        for m in range(2,6):
            for ps in ((Q(1,2),)*m, (Q(1,8),)*m, tuple(Q(1,2*i+3) for i in range(m))):
                qs = [2*p*(1-p) for p in ps]
                self.assertEqual(enumerate_probs(ps), coupons(qs))

    def test_direct_patterns(self):
        for m in (2, 3, 8, 128):
            self.assertEqual(active([0]*(2*m)), [0])
            for i in range(m):
                bits = [0]*(2*m)
                bits[2*i] = 1
                self.assertEqual(active(bits), [i+1])

    def test_exact_coverage_and_intervals(self):
        for m in (2,3,4):
            for theta, single in ((Q(1),False),(Q(1,3),False),(Q(1,2),True)):
                law = Collector.paired(m, Q(1,m), theta, single)
                rates = [law.g] + [law.a]*(m-1) + [law.weak]
                for n, cdf in enumerate(markov(rates, 18)):
                    self.assertEqual(law.exact(n), cdf)
                    for union, reference in ((False, cdf),
                            (True, 1-sum((1-p)**n for p in rates))):
                        lo, hi = law.bounds(n, union)
                        self.assertLessEqual(lo, reference)
                        self.assertLessEqual(reference, hi)
                        self.assertLessEqual(reference, cdf)

    def test_mean(self):
        for m in range(2,6):
            for q in (Q(1,2),Q(1,m),Q(7,32)):
                self.assertEqual(Collector.paired(m,q).mean(), expected(coupons([q]*m)))

    def test_minimum_deadlines(self):
        for m in (2,3,4):
            law = Collector.paired(m, Q(1,m))
            cdfs = list(markov(coupons([Q(1,m)]*m), 100))
            for t in (Q(1,2), Q(19,20), Q(99,100), Q(999,1000)):
                n = next(k for k,cdf in enumerate(cdfs) if cdf >= t)
                self.assertEqual(n, law.deadline(t))
                self.assertGreaterEqual(law.deadline(t, union=True), n)
        self.assertIsNone(Collector.paired(8, Q(0)).deadline(Q(1,2)))

    def test_fixed_product_smoothing(self):
        # 3/4 * 16/27 = (2/3)^2. Other pair probabilities are untouched.
        for rest in ([], [Q(1,6)], [Q(1,4), Q(1,3)]):
            tilted = coupons([Q(1,4), Q(11,27)] + rest)
            equal = coupons([Q(1,3), Q(1,3)] + rest)
            self.assertEqual(tilted[0], equal[0])
            self.assertEqual(tilted[3:], equal[3:])
            self.assertLess(sum(equal), sum(tilted))
            for n,(f,h) in enumerate(zip(markov(tilted,32), markov(equal,32))):
                if n < len(equal):
                    self.assertEqual(f,h)
                else:
                    self.assertLess(f,h)

    def test_grid(self):
        for m in (8,16,32,64,128):
            for bits in (4,6,8,10,12):
                p = rounded_bias(m, bits)
                s = Q(1,1 << (bits+1))
                self.assertLessEqual(2*(p-s)*(1-p+s), Q(1,m))
                self.assertGreater(2*(p+s)*(1-p-s), Q(1,m))

    def test_power_error(self):
        for n in (0,1,2,3,7,17,88,1067):
            for x in (Q(0),Q(1,3),Q(7,8),Q(123,125),Q(1)):
                for bits in (4,16,64,160):
                    scale = 1 << bits
                    f = fixed_power(int(x*scale),n,bits)
                    error = x**n * scale - f
                    self.assertLessEqual(0, error)
                    self.assertLessEqual(error, 2*n)


if __name__ == "__main__":
    unittest.main(verbosity=2)

