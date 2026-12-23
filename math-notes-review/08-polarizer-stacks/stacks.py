"""Power transmission through rotated linear polarizers. Python 3.10+.

Angles are radians internally. There are n gaps, n-1 inserted plates and
two exact endpoint axes. Input power is measured after the input polarizer.
Only inserted plates contribute an aligned power factor eta. Natural logs.

python3 -B stacks.py --write-csv    run tests and generate all four tables
python3 -B stacks.py --check -v     rerun tests and compare the saved tables
"""
import argparse
import csv
from functools import lru_cache
from io import StringIO
from itertools import product
from math import atan, cos, degrees, exp, fsum, hypot, isclose, log, pi, prod, radians, sin, sqrt
from pathlib import Path
import unittest

ANGLES = (45, 90)
ETAS = (.80, .87, .90, .95, .98, .995, 1.0)
ERRORS = (0, 1, 3, 5, 10)
NMAX = 32


def radii(tolerances):
    """Gap error radii from the n-1 internal axis tolerances."""
    if not tolerances or any(not 0 <= d < pi/2 for d in tolerances):
        raise ValueError("expected at least one bounded internal tolerance")
    a = (0.0, *tolerances, 0.0)
    d = tuple(x+y for x, y in zip(a, a[1:]))
    if any(z >= pi/2 for z in d):
        raise ValueError("adjacent tolerances leave no feasible gap")
    return d


def inverse_slope(multiplier, d):
    """Invert sin(2*x)/(cos(x)^2 - sin(d)^2) on 0 <= x < pi/2 - d."""
    c = cos(d)
    return atan(multiplier*c*c / (1 + hypot(1, multiplier*sin(d)*c)))


@lru_cache(maxsize=512)
def optimize(angle, tolerances):
    """Unique optimum for a fixed gap count. Plate losses add a constant."""
    d = radii(tolerances)
    if not 0 <= angle < fsum(pi/2-v for v in d):
        raise ValueError("infeasible total angle")
    if angle == 0 or min(d) == max(d):
        return (angle/len(d),)*len(d)
    lo, hi = 0.0, 1.0
    while fsum(inverse_slope(hi, v) for v in d) < angle:
        hi *= 2
    for _ in range(64):
        mid = (lo+hi)/2
        if fsum(inverse_slope(mid, v) for v in d) < angle:
            lo = mid
        else:
            hi = mid
    return tuple(inverse_slope((lo+hi)/2, v) for v in d)


def loss(gaps, tolerances, eta):
    """Maximum expected negative log power over all centered bounded laws."""
    d = radii(tolerances)
    if not 0 < eta <= 1 or len(gaps) != len(d):
        raise ValueError("check gap count and transmission")
    if any(not 0 <= x < pi/2-v for x, v in zip(gaps, d)):
        raise ValueError("an angular error may reach a crossed pair")
    return -len(tolerances)*log(eta) - fsum(
        log(cos(x)**2 - sin(v)**2) for x, v in zip(gaps, d))


def power(gaps, errors, eta):
    """Realized rank-one power, excluding any fixed analyzer loss."""
    e = (0.0, *errors, 0.0)
    return eta**len(errors) * prod(cos(x+b-a)**2 for x, a, b in zip(gaps, e, e[1:]))


def endpoint_dp(gaps, tolerances, eta):
    """Pathwise minimum power, independent-sign mean log power and mean power.

    Each state conditions on the current axis error. Previous signs have equal
    weights in the two expectations. The minimum uses all previous signs.
    Concavity of log power in the full error vector puts a minimum at a corner.
    """
    states = [(0.0, 1.0, 0.0, 1.0)]
    for x, d in zip(gaps, (*tolerances, 0.0)):
        following = []
        for y in ((-d, d) if d else (0.0,)):
            values = []
            for z, worst, mean_log, mean in states:
                factor = cos(x+y-z)**2
                values.append((worst*factor, mean_log+log(factor), mean*factor))
            mins, logs, means = zip(*values)
            following.append((y, min(mins), fsum(logs)/len(logs), fsum(means)/len(means)))
        states = following
    _, worst, mean_log, mean = states[0]
    align = eta**len(tolerances)
    return align*worst, log(align)+mean_log, align*mean


def jones_power(gaps, eta, extinction, sign):
    """Nominal coherent power with relative leakage phase 0 (+1) or pi (-1).

    Carry the two field components in the latest plate's local coordinates.
    The final analyzer is ideal. This is a different model from loss().
    """
    if extinction < 1 or sign not in (-1, 1) or not 0 < eta <= 1:
        raise ValueError("invalid diattenuator")
    a, b = 1.0, 0.0
    for x in gaps[:-1]:
        c, s = cos(x), sin(x)
        a, b = sqrt(eta)*(a*c+b*s), sign*sqrt(eta/extinction)*(b*c-a*s)
    return (a*cos(gaps[-1]) + b*sin(gaps[-1]))**2


def evaluate(angle_deg, tolerances_deg, eta):
    """Compare robust and equal gaps, evaluating each at its own settings."""
    a = radians(angle_deg)
    t = tuple(map(radians, tolerances_deg))
    n = len(t)+1
    equal = (a/n,)*n
    opt = optimize(a, t)
    result = dict(angle_deg=angle_deg, eta=eta, n=n, plates=n-1,
                  first_gap_deg=degrees(opt[0]), min_gap_deg=degrees(min(opt)),
                  max_gap_deg=degrees(max(opt)))
    for name, gaps in (("equal", equal), ("opt", opt)):
        ell = loss(gaps, t, eta)
        worst, mean_log, mean = endpoint_dp(gaps, t, eta)
        result.update({name+"_nominal": power(gaps, (0.0,)*(n-1), eta),
                       name+"_robust_loss": ell, name+"_robust_geo": exp(-ell),
                       name+"_min_power": worst, name+"_iid_log": mean_log,
                       name+"_iid_geo": exp(mean_log), name+"_iid_mean": mean})
    result["gain_pp"] = 100*(result["opt_robust_geo"]-result["equal_robust_geo"])
    return result


def uniform(angle, eta, delta, n):
    return dict(delta_deg=delta, **evaluate(angle, (delta,)*(n-1), eta))


@lru_cache(maxsize=1)
def grid():
    return [uniform(angle, eta, delta, n)
            for angle, eta, delta in product(ANGLES, ETAS, ERRORS)
            for n in range(2, NMAX+1)]


def optima():
    """Use a growing lower bound on loss to check beyond the tabulated n."""
    rows = grid()
    for start in range(0, len(rows), NMAX-1):
        part = rows[start:start+NMAX-1]
        pick = min(part, key=lambda r: r["opt_robust_loss"])
        a, eta, delta = pick["angle_deg"], pick["eta"], pick["delta_deg"]
        best = pick
        alpha = -log(eta) + 4*radians(delta)**2
        n = NMAX+1
        if alpha:
            while True:
                # -2 log cos u >= u^2 and sum x_i^2 >= angle^2/n.
                bound = alpha*n + radians(a)**2/n + log(eta) - 6*radians(delta)**2
                if n >= radians(a)/sqrt(alpha) and bound > best["opt_robust_loss"]:
                    break
                candidate = uniform(a, eta, delta, n)
                if candidate["opt_robust_loss"] < best["opt_robust_loss"]:
                    best = candidate
                n += 1
        yield dict(angle_deg=a, eta=eta, delta_deg=delta, best_n_2_32=pick["n"],
                   geo_2_32=pick["opt_robust_geo"], best_n=best["n"] if alpha else "",
                   best_geo_or_sup=best["opt_robust_geo"] if alpha else 1,
                   tail_from_n=n if alpha else "", tail_loss_lower=bound if alpha else "",
                   best_loss_or_inf=best["opt_robust_loss"] if alpha else 0)


def sequence(values):
    return " ".join(format(x, ".10g") for x in values)


def heterogeneous():
    profiles = {"central": (1, 1, 15, 1, 1), "central_large": (1, 1, 30, 1, 1),
                "block": (1, 1, 15, 15, 15, 1, 1), "edge": (20, 20, 2, 2, 2),
                "alternating": (1, 15, 1, 15, 1, 15, 1),
                "gradient": (0, 3, 6, 9, 12, 15, 18)}
    for name, a, eta in product(profiles, ANGLES, (.95, .995)):
        t = profiles[name]
        gaps = optimize(radians(a), tuple(map(radians, t)))
        yield dict(profile=name, tolerances_deg=sequence(t),
                   opt_gaps_deg=sequence(map(degrees, gaps)), **evaluate(a, t, eta))


def extinction():
    # Component-scale scenario from Edmund Optics #12-649, 550 nm ER.
    # See README for assumptions. Neither phase is specified by the vendor.
    cases = [("illustration", .95, r) for r in (100, 1000, 10000)]
    cases += [("EO_12_649_scale", eta, 885) for eta in (.845, .87, .895)]
    for (label, eta, er), n in product(cases, (2, 3, 4, 5, 6, 7, 8, 12, 16, 24, 32)):
        gaps = (pi/(2*n),)*n
        ideal = power(gaps, (0.0,)*(n-1), eta)
        plus = jones_power(gaps, eta, er, 1)
        minus = jones_power(gaps, eta, er, -1)
        yield dict(case=label, angle_deg=90, eta=eta, extinction_power_ratio=er,
                   n=n, plates=n-1, ideal_power=ideal, phase_0=plus, phase_pi=minus,
                   phase_0_change_pp=100*(plus-ideal), phase_pi_change_pp=100*(minus-ideal))


class StackTests(unittest.TestCase):
    def test_separation_and_gradient(self):
        for n, angle, delta in product((2, 3, 5, 12, 32), ANGLES, ERRORS):
            t = (radians(delta),)*(n-1)
            x = optimize(radians(angle), t)
            self.assertAlmostEqual(fsum(x), radians(angle), places=13)
            slopes = []
            for u, d in zip(x, radii(t)):
                self.assertTrue(0 < u < pi/2-d)
                slope = sin(2*u)/(cos(u)**2 - sin(d)**2)
                # Independent derivative via central differences of endpoint logs.
                f = lambda z: -log(cos(z+d))-log(cos(z-d))
                self.assertAlmostEqual(slope, (f(u+1e-6)-f(u-1e-6))/2e-6, places=8)
                slopes.append(slope)
            self.assertLess(max(slopes)-min(slopes), 1e-12)
            if delta == 0 or n == 2:
                self.assertAlmostEqual(x[0], radians(angle)/n)
            else:
                self.assertGreater(x[0], x[1])

    def test_error_enumeration(self):
        for n in range(2, 9):
            t = tuple(radians(i%4*3+1) for i in range(n-1))
            x = optimize(pi/2, t)
            eta = .95
            values = [power(x, e, eta) for e in product(*[(-r, r) for r in t])]
            worst, mean_log, mean = endpoint_dp(x, t, eta)
            self.assertAlmostEqual(min(values), worst)
            self.assertAlmostEqual(fsum(map(log, values))/len(values), mean_log)
            self.assertAlmostEqual(fsum(values)/len(values), mean)
            e = tuple((-1)**i*r for i, r in enumerate(t))
            anti = [power(x, e, eta), power(x, tuple(-v for v in e), eta)]
            self.assertAlmostEqual(-fsum(map(log, anti))/2, loss(x, t, eta))
            # Every equally weighted opposite pair is a centered law, including
            # nonvertex points. None can have a smaller geometric mean.
            for e in product(*[(-r, 0.0, r) for r in t]):
                reverse = tuple(-v for v in e)
                geo = sqrt(power(x, e, eta)*power(x, reverse, eta))
                self.assertGreaterEqual(geo+1e-13, exp(-loss(x, t, eta)))

    def test_nominal_and_order(self):
        for r in grid() + list(heterogeneous()):
            n, a = r["n"], radians(r["angle_deg"])
            nominal = r["eta"]**(n-1)*cos(a/n)**(2*n)
            self.assertAlmostEqual(r["equal_nominal"], nominal)
            self.assertGreaterEqual(r["gain_pp"], -1e-10)
            if r.get("delta_deg") == 0 or n == 2:
                self.assertEqual(r["gain_pp"], 0)
            self.assertLessEqual(r["opt_nominal"], nominal+1e-12)
            for name in ("opt_", "equal_"):
                keys = ("min_power", "robust_geo", "iid_geo", "iid_mean")
                v = [r[name+k] for k in keys]
                self.assertTrue(all(0 < z <= 1 for z in v))
                self.assertTrue(all(u <= w+1e-12 for u, w in zip(v, v[1:])))

    def test_best_counts(self):
        summary = list(optima())
        self.assertEqual(len(grid()), 2170)
        self.assertEqual(len(summary), 70)
        for r in summary:
            if r["best_n"] == "":
                self.assertEqual((r["eta"], r["delta_deg"]), (1, 0))
                continue
            self.assertGreater(r["tail_loss_lower"], r["best_loss_or_inf"])
            self.assertLess(r["best_n"], r["tail_from_n"])
            if r["angle_deg"] == 90 and r["delta_deg"] == 0 and r["eta"] in (.98, .95):
                self.assertEqual(r["best_n"], {.98: 11, .95: 7}[r["eta"]])

    def test_jones(self):
        for r in extinction():
            n, eta = r["n"], r["eta"]
            gaps = (pi/(2*n),)*n
            for sign, label in ((1, "phase_0"), (-1, "phase_pi")):
                # Independent lab-frame rotated diagonal Jones products.
                x, y = 1.0, 0.0
                for i in range(1, n):
                    c, s = cos(i*gaps[0]), sin(i*gaps[0])
                    a, b = sqrt(eta), sign*sqrt(eta/r["extinction_power_ratio"])
                    p, q, u = a*c*c+b*s*s, (a-b)*s*c, a*s*s+b*c*c
                    x, y = p*x+q*y, q*x+u*y
                self.assertAlmostEqual(y*y, r[label], places=12)
                self.assertAlmostEqual(jones_power(gaps, eta, float("inf"), sign),
                                       r["ideal_power"], places=12)
                self.assertTrue(0 <= r[label] <= eta**(n-1))
                if n == 2:
                    self.assertAlmostEqual(r[label],
                        eta*(1-sign/sqrt(r["extinction_power_ratio"]))**2/4)

    def test_domain(self):
        with self.assertRaises(ValueError):
            optimize(pi/2, (pi/4,))
        with self.assertRaises(ValueError):
            radii((pi/3, pi/3))
        with self.assertRaises(ValueError):
            loss((pi/3, pi/6), (pi/5,), .95)
        with self.assertRaises(ValueError):
            loss((pi/4, pi/4), (0,), 1.1)
        self.assertEqual(optimize(0, (.1,)), (0.0, 0.0))


def render(rows):
    rows = list(rows)
    out = StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(x, ".11g") if isinstance(x, float) else x
                         for k, x in row.items()})
    return out.getvalue().encode("utf-8")


def matches(saved, computed):
    """Permit small platform differences in the last displayed digits."""
    if saved == computed:
        return True
    a, b = (list(csv.reader(StringIO(data.decode("utf-8")))) for data in (saved, computed))
    if len(a) != len(b) or a[0] != b[0]:
        return False
    for left, right in zip(a[1:], b[1:]):
        if len(left) != len(right):
            return False
        for key, u, v in zip(a[0], left, right):
            if u == v:
                continue
            try:
                x, y = list(map(float, u.split())), list(map(float, v.split()))
            except ValueError:
                return False
            tol = 1e-9 if key == "opt_gaps_deg" else 1e-10
            if len(x) != len(y) or not all(isclose(p, q, rel_tol=tol, abs_tol=2e-12)
                                           for p, q in zip(x, y)):
                return False
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write-csv", "--regenerate", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(StackTests)
    if not unittest.TextTestRunner(verbosity=2 if args.verbose else 1).run(tests).wasSuccessful():
        raise SystemExit(1)
    if args.check or args.write_csv:
        for source in (grid, optima, heterogeneous, extinction):
            path = Path(__file__).with_name(source.__name__+".csv")
            data = render(source())
            if args.write_csv:
                path.write_bytes(data)
            elif not path.is_file() or not matches(path.read_bytes(), data):
                raise SystemExit(f"{path.name} missing or differs from recomputed values")
            print("wrote" if args.write_csv else "checked", path.name,
                  len(data.splitlines())-1, "rows")
