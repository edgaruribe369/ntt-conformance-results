"""Numerical bounds on the best pathwise power of a polarizer stack.

Use python3 -B floor.py --check -v to verify the saved table, or
python3 -B floor.py --write-csv to regenerate it. All angles are radians
except the degree fields in the CSV. Power excludes analyzer insertion loss.
"""
import argparse
import csv
from functools import lru_cache
from io import StringIO
from itertools import product
from math import atan, cos, degrees, exp, fsum, hypot, isclose, log, pi, radians, sqrt, tan
from pathlib import Path
import unittest

from stacks import endpoint_dp, loss, optimize, power, radii


def invert(lam, z, p):
    """Minimize weighted gap loss minus lam*x, allowing closed endpoint limits."""
    cap = pi/2-abs(z)
    if p == 0 or p == 1:
        return min(cap, max(0.0, atan(lam/2)-(2*p-1)*z))
    u, h = tan(z), 2*p-1
    if lam <= 2*h*u:
        return 0.0
    # Rationalized positive root of the quadratic in tan(x). hypot keeps the
    # discriminant stable even for strongly imbalanced scenario weights.
    root = hypot(lam*u+h*(1-u*u), 2*sqrt(p*(1-p))*(1+u*u))
    return atan((lam-2*h*u)/(1+u*u+root))


def minimize_pair(angle, z, p):
    """Return gaps minimizing p*loss(+) + (1-p)*loss(-) at a fixed p."""
    if not 0 <= p <= 1 or not 0 <= angle < fsum(pi/2-abs(a) for a in z):
        raise ValueError("invalid weight or rotation")
    lo = min(2*(2*p-1)*tan(a) for a in z)
    hi = max(1.0, lo+1)
    while fsum(invert(hi, a, p) for a in z) < angle:
        hi *= 2
    for _ in range(58):
        mid = (lo+hi)/2
        if fsum(invert(mid, a, p) for a in z) < angle:
            lo = mid
        else:
            hi = mid
    return tuple(invert((lo+hi)/2, a, p) for a in z)


def pattern_loss(x, z, sign):
    angles = [u+sign*v for u, v in zip(x, z)]
    if any(abs(t) >= pi/2 for t in angles):
        return float("inf")
    return -2*fsum(log(cos(t)) for t in angles)


def two_patterns(angle, tolerances):
    """Maximize the two-scenario loss lower bound, using its decreasing slope."""
    z = tuple((-1)**i*d for i, d in enumerate(radii(tolerances)))

    def solve(p):
        x = minimize_pair(angle, z, p)
        return x, pattern_loss(x, z, 1), pattern_loss(x, z, -1)

    # For p=0 or 1 the unused scenario may have infinite limiting loss.
    x, a, b = solve(0.0)
    if a <= b:
        return 0.0, x, b
    x, a, b = solve(1.0)
    if a >= b:
        return 1.0, x, a
    lo, hi = 0.0, 1.0
    for _ in range(50):
        p = (lo+hi)/2
        x, a, b = solve(p)
        if abs(a-b) < 2e-15:
            break
        if a > b:
            lo = p
        else:
            hi = p
    return p, x, p*a+(1-p)*b


def trial(tol_deg, eta):
    t = tuple(map(radians, tol_deg))
    n = len(t)+1
    geometric = optimize(pi/2, t)
    baseline = endpoint_dp(geometric, t, eta)[0]
    p, x, angular = two_patterns(pi/2, t)
    if p == .5:
        x = geometric  # same optimum, avoid reporting numerical gain at equality
    if any(u < 0 or u+v >= pi/2 for u, v in zip(x, radii(t))):
        raise ArithmeticError("candidate outside the safe angular interval")
    candidate = endpoint_dp(x, t, eta)[0]
    lower = max(candidate, baseline)
    upper = eta**(n-1)*exp(-angular)
    return dict(angle_deg=90, n=n, eta=eta, tolerances_deg=" ".join(map(str, tol_deg)),
                p_plus=p, candidate_gaps_deg=" ".join(format(degrees(a), ".10g") for a in x),
                geometric_opt_floor=baseline, candidate_floor=candidate,
                lower=lower, upper=upper, bound_gap=max(0.0, upper-lower),
                gain_pp=100*(lower-baseline), candidate_robust_geo=exp(-loss(x, t, eta)))


@lru_cache(maxsize=1)
def rows():
    cases = [trial((d,)*(n-1), .98) for d, n in product((1, 5, 10), range(2, 13))]
    return cases + [trial((20, 20, 2, 2, 2), .995)]


class Checks(unittest.TestCase):
    def test_inverse(self):
        for z, p, lam in product(map(radians, (-40, -10, 0, 10, 40)),
                                 (0, .1, .5, .95, 1), (-2, -.1, 0, .3, 1, 5, 40)):
            x = invert(lam, z, p)
            cap = pi/2-abs(z)
            self.assertTrue(0 <= x <= cap)
            slope = 2*p*tan(x+z)+2*(1-p)*tan(x-z)
            if x == 0:
                self.assertLessEqual(lam, slope+1e-12)
            elif x == cap:
                self.assertGreaterEqual(lam, slope-1e-12)
            else:
                self.assertAlmostEqual(slope, lam, places=10)

    def test_pair_certificate(self):
        self.assertEqual(len(rows()), 34)
        for r in rows():
            t = tuple(map(radians, map(float, r["tolerances_deg"].split())))
            eta = r["eta"]
            x = tuple(map(radians, map(float, r["candidate_gaps_deg"].split())))
            self.assertAlmostEqual(fsum(x), pi/2, places=8)
            self.assertTrue(all(0 <= a < pi/2-b for a, b in zip(x, radii(t))))
            e = tuple((-1)**i*v for i, v in enumerate(t))
            plus, minus = (power(x, tuple(s*a for a in e), eta) for s in (1, -1))
            p = r["p_plus"]
            self.assertAlmostEqual(plus**p*minus**(1-p), r["upper"], places=8)
            if 0 < p < 1:
                self.assertAlmostEqual(plus, minus, places=8)
            self.assertLessEqual(r["lower"], r["upper"]+1e-12)
            self.assertGreaterEqual(r["upper"], r["geometric_opt_floor"]-1e-12)
            self.assertLess(abs(r["upper"]-r["lower"]), 1e-11)

    def test_all_corners(self):
        # Independent brute-force check over all 2^(n-1) sign assignments.
        for r in rows():
            t = tuple(map(radians, map(float, r["tolerances_deg"].split())))
            x = tuple(map(radians, map(float, r["candidate_gaps_deg"].split())))
            corners = product(*[(-d, d) for d in t])
            self.assertAlmostEqual(min(power(x, e, r["eta"]) for e in corners),
                                   r["candidate_floor"], places=8)

    def test_equal_weights(self):
        for t in ((.02, .1, .02), (.3, .3, .09, .09, .09), (.1,)*7):
            z = tuple((-1)**i*d for i, d in enumerate(radii(t)))
            x = minimize_pair(pi/2, z, .5)
            for a, b in zip(x, optimize(pi/2, t)):
                self.assertAlmostEqual(a, b, places=12)
            self.assertAlmostEqual((pattern_loss(x,z,1)+pattern_loss(x,z,-1))/2,
                                   loss(x,t,1), places=12)
        p, x, dual = two_patterns(pi/2, (0.0,)*3)
        self.assertEqual(p, 0)
        self.assertAlmostEqual(exp(-dual), cos(pi/8)**8)

    def test_uniform_switch_inequalities(self):
        # The switch argument in FLOOR.md also applies at other rotations
        # and when one or more constrained gap optima are zero.
        for n, deg, angle in product((3, 4, 5, 8, 11), (1, 10, 30), (12, 90)):
            t = (radians(deg),)*(n-1)
            p, x, v = two_patterns(radians(angle), t)
            self.assertTrue(0 < p < 1)
            partial = 0.0
            for i, (u, d) in enumerate(zip(x, radii(t))):
                z = (-1)**i*d
                plus, minus = -2*log(cos(u+z)), -2*log(cos(u-z))
                new = partial + (plus-minus)/2
                if 0 < i < n-1:
                    penalty = (plus+minus)/2 + 2*log(cos(u))
                    self.assertLessEqual(abs(partial+new), penalty+1e-11)
                partial = new
            self.assertAlmostEqual(partial, 0, places=11)
            self.assertAlmostEqual(endpoint_dp(x, t, 1)[0], exp(-v), places=11)

    def test_two_blocks_need_different_patterns(self):
        # A fixed middle axis separates identical triples of gaps. The two
        # global alternating patterns reverse their local roles in block two.
        r = trial((20, 20, 0, 20, 20), .995)
        self.assertGreater(r["bound_gap"], .023)
        t = (radians(20),)*2
        _, x, value = two_patterns(pi/4, t)
        # Instead repeat the same local sign pattern in each block. Equal
        # rotation minimizes this convex symmetric two-block objective.
        better_upper = .995**5*exp(-2*value)
        better_floor = endpoint_dp(x+x, t+(0,)+t, .995)[0]
        self.assertAlmostEqual(better_upper, better_floor, places=12)
        self.assertLess(better_upper, r["upper"]-.001)
        self.assertGreater(better_floor, r["lower"]+.02)
        # Center error zero stays admissible with a 0.1 degree center radius.
        positive = trial((20, 20, .1, 20, 20), .995)
        self.assertLess(better_upper, positive["upper"]-.0005)


def render():
    out = StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows()[0]), lineterminator="\n")
    writer.writeheader()
    for r in rows():
        writer.writerow({k: format(v, ".12g") if isinstance(v, float) else v
                         for k, v in r.items()})
    return out.getvalue()


def matches(actual, expected):
    if actual == expected:
        return True
    a, b = [list(csv.reader(StringIO(s))) for s in (actual, expected)]
    if len(a) != len(b) or a[0] != b[0]:
        return False
    for u, v in zip(a[1:], b[1:]):
        if len(u) != len(v):
            return False
        for x, y in zip(u, v):
            if x == y:
                continue
            left, right = list(map(float, x.split())), list(map(float, y.split()))
            if len(left) != len(right) or not all(isclose(i,j,rel_tol=2e-9,abs_tol=2e-12)
                                                    for i,j in zip(left,right)):
                return False
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write-csv", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(Checks)
    if not unittest.TextTestRunner(verbosity=2 if args.verbose else 1).run(tests).wasSuccessful():
        raise SystemExit(1)
    if args.check or args.write_csv:
        path = Path(__file__).with_name("floor.csv")
        data = render()
        if args.write_csv:
            path.write_text(data, encoding="ascii")
        elif not path.is_file() or not matches(path.read_text(encoding="ascii"), data):
            raise SystemExit("floor.csv differs from recomputed results")
        print("wrote" if args.write_csv else "checked", path.name, len(rows()), "rows")
