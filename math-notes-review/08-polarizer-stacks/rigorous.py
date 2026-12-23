"""Proof bounds for the decimal designs in floor.csv. Uses no optimizer or libm.

python3 -B rigorous.py --check -v     test and compare the released CSV
python3 -B rigorous.py --write-csv    test and regenerate rigorous.csv
"""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from io import StringIO
from itertools import product
from math import prod
from pathlib import Path
import unittest


HERE = Path(__file__).resolve().parent
S = 10**40  # Interval endpoints are integers scaled by S.
DIGITS = 24
U = 10**DIGITS


def down(x):
    return x.numerator // x.denominator


def up(x):
    return -down(-x)


def decimal(k, digits=DIGITS):
    """Exactly format the integer k times 10**(-digits)."""
    whole, tail = divmod(abs(k), 10**digits)
    return ("-" if k < 0 else "") + str(whole) + "." + str(tail).zfill(digits)


def finite(x):
    """Print an exact terminating rational, refusing any rounding."""
    for places in range(80):
        if x.denominator == 1:
            return str(x.numerator) if not places else decimal(x.numerator, places)
        x *= 10
    raise ValueError("Nonterminating or very long decimal")


def atan_reciprocal(k, terms):
    # Alternating series for atan(1/k), bracketed by consecutive partial sums.
    a = sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(terms))
    b = a + Q((-1)**terms,(2*terms+1)*k**(2*terms+1))
    return min(a,b), max(a,b)


def pi_interval():
    a,b = atan_reciprocal(5,36)
    c,d = atan_reciprocal(239,12)
    return down(S*(16*a-4*d)), up(S*(16*b-4*c))


PI_LOW,PI_HIGH = pi_interval()


def taylor(xlo,xhi,order):
    """Fixed-point sine (order=1) or cosine (order=0) at a nonnegative angle."""
    low,high = (xlo,xhi) if order else (S,S)
    lo = hi = 0
    # Alternating bounds at indices 21 (lower) and 22 (upper).
    for j in range(23):
        if j % 2:
            lo -= high
            hi -= low
        else:
            if j != 22:
                lo += low
            hi += high
        n = order + 2*j
        den = S*S*(n+1)*(n+2)
        low = low*xlo*xlo // den
        high = -((-high*xhi*xhi)//den)
    return lo,hi


@lru_cache(maxsize=None)
def trig(degrees):
    """Scaled cosine and tangent intervals. Degrees must be rational."""
    if abs(degrees) >= 90:
        raise ValueError("Outside the open positive-cosine interval")
    if degrees < 0:
        cs,(lo,hi) = trig(-degrees)
        return cs,(-hi,-lo)
    a = down(PI_LOW*degrees/180)
    b = up(PI_HIGH*degrees/180)
    s,t = taylor(a,b,1)
    u,v = taylor(a,b,0)
    if not (0 < u <= v and s <= t):
        raise ArithmeticError("Insufficient working precision for tangent")
    # Sine and cosine lie in [0,1] on this domain.
    s,t,v = max(0,s),min(S,t),min(S,v)
    return (u,v),(s*S//v, -((-t*S)//u))


def prepare(row):
    n = int(row["n"])
    eta,p = Q(row["eta"]),Q(row["p_plus"])
    x = tuple(map(Q,row["candidate_gaps_deg"].split()))
    t = (Q(0), *map(Q,row["tolerances_deg"].split()), Q(0))
    if len(x)!=n or len(t)!=n+1 or n<2 or Q(row["angle_deg"])!=90:
        raise ValueError("Unexpected dimensions or prescribed angle")
    if not (0 < eta <= 1 and 0 <= p <= 1 and min(t) >= 0):
        raise ValueError("Invalid transmission, weight or tolerance")
    delta = Q(90)-sum(x)
    x = x[:-1]+(x[-1]+delta,)
    if min(x)<0 or sum(x)!=90 or any(x[i]+t[i]+t[i+1]>=90 for i in range(n)):
        raise ValueError("Repaired design is not safe")
    return x,t,eta,p,delta


def corner_bounds(x,t):
    """Two-state minimum product DP. Denominator S**(2*n) is implicit."""
    states = {Q(0):(1,1)}
    for gap,d in zip(x,t[1:]):
        following = {}
        for b in {-d,d}:
            candidates = []
            for a,(lower,upper) in states.items():
                (u,v),_ = trig(gap+b-a)
                candidates.append((lower*u*u,upper*v*v))
            following[b] = min(c[0] for c in candidates),min(c[1] for c in candidates)
        states = following
    return states[0]


def certify(row):
    x,t,eta,p,delta = prepare(row)
    n = len(x)
    factor = eta**(n-1) / S**(2*n)
    a,b = corner_bounds(x,t)
    candidate = (factor*a,factor*b)
    plus = minus = 1
    lows,highs = [],[]
    for i,gap in enumerate(x):
        # Interior error signs start + at the first movable axis.
        z = (-1)**i * (t[i]+t[i+1])
        (_,pmax),(pl,pu) = trig(gap+z)
        (_,mmax),(ml,mu) = trig(gap-z)
        plus *= pmax*pmax
        minus *= mmax*mmax
        lows.append(2*(p*pl+(1-p)*ml)/S)
        highs.append(2*(p*pu+(1-p)*mu)/S)
    span = max(highs)-min(lows)
    correction = Q(PI_HIGH,2*S)*span
    if not (0 <= correction < 1):
        raise ArithmeticError("Cannot apply exponential relaxation")
    plus,minus = factor*plus,factor*minus
    best = min(Q(1),max(plus,minus)/(1-correction))
    lower,upper = down(candidate[0]*U),up(best*U)
    if not (0 <= lower <= upper <= U):
        raise ArithmeticError("Inconsistent bounds")
    return dict(n=n,eta=row["eta"],tolerances_deg=row["tolerances_deg"],p_plus=row["p_plus"],
                last_adjustment_deg=finite(delta),repaired_gaps_deg=" ".join(map(finite,x)),
                candidate_lower=decimal(lower),candidate_upper=decimal(up(candidate[1]*U)),
                plus_upper=decimal(up(plus*U)),minus_upper=decimal(up(minus*U)),
                gradient_span_upper=decimal(up(span*U)),
                correction_upper=decimal(up(correction*U)),
                optimum_lower=decimal(lower),optimum_upper=decimal(upper),
                bound_gap=decimal(upper-lower))


def inputs():
    with (HERE/"floor.csv").open(encoding="ascii",newline="") as f:
        return list(csv.DictReader(f))


def render():
    results = [certify(row) for row in inputs()]
    buf = StringIO(newline="")
    w = csv.DictWriter(buf,fieldnames=list(results[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(results)
    return buf.getvalue().encode("ascii"),results


class Checks(unittest.TestCase):
    def test_machin_and_special_angles(self):
        self.assertEqual(PI_LOW,31415926535897932384626433832795028841971)
        self.assertEqual(PI_HIGH,PI_LOW+1)
        for degrees,squared in ((0,Q(1)),(30,Q(3,4)),(45,Q(1,2)),(60,Q(1,4))):
            (lo,hi),_ = trig(Q(degrees))
            self.assertLessEqual(lo*lo,squared*S*S)
            self.assertGreaterEqual(hi*hi,squared*S*S)
        for deg in (-45,0,45):
            _,(lo,hi) = trig(Q(deg))
            self.assertLessEqual(lo,deg*S//45)
            self.assertGreaterEqual(hi,deg*S//45)

    def test_known_optimum(self):
        row = dict(n=2,eta="0.98",angle_deg=90,p_plus="0.5",tolerances_deg="0",
                   candidate_gaps_deg="45 45.00001")
        result = certify(row)
        self.assertEqual(result["repaired_gaps_deg"],"45 45")
        self.assertLessEqual(Q(result["optimum_lower"]),Q(49,200))
        self.assertGreaterEqual(Q(result["optimum_upper"]),Q(49,200))
        self.assertLessEqual(Q(result["bound_gap"]),Q(2,U))
        row["tolerances_deg"] = "45"
        with self.assertRaises(ValueError):
            certify(row)

    def test_all_corners(self):
        for row in inputs():
            x,t,_,_,_ = prepare(row)
            # Precompute individual edges, then enumerate every complete path.
            edges = [{(a,b):trig(gap+b-a)[0] for a in (-t[i],t[i])
                      for b in (-t[i+1],t[i+1])} for i,gap in enumerate(x)]
            def paths():
                for interior in product(*[(-v,v) for v in t[1:-1]]):
                    e = (0,*interior,0)
                    yield [edge[a,b] for edge,a,b in zip(edges,e,e[1:])]
            expected = tuple(min(prod(v[j] for v in path)**2 for path in paths())
                             for j in (0,1))
            self.assertEqual(corner_bounds(x,t),expected)

    def test_global_intervals(self):
        rows = inputs()
        self.assertEqual(len(rows),34)
        for row in rows:
            r = certify(row)
            self.assertEqual(sum(map(Q,r["repaired_gaps_deg"].split())),90)
            self.assertLessEqual(Q(r["candidate_upper"]),Q(r["optimum_upper"]))
            self.assertLessEqual(Q(r["optimum_lower"]),Q(r["candidate_upper"]))
            self.assertEqual(Q(r["optimum_upper"])-Q(r["optimum_lower"]),Q(r["bound_gap"]))
            self.assertLess(Q(r["bound_gap"]),Q(1,10**7))


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    group = arg.add_mutually_exclusive_group()
    group.add_argument("--check",action="store_true")
    group.add_argument("--write-csv",action="store_true")
    arg.add_argument("-v","--verbose",action="store_true")
    opts = arg.parse_args()
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(Checks)
    if not unittest.TextTestRunner(verbosity=2 if opts.verbose else 1).run(tests).wasSuccessful():
        raise SystemExit(1)
    data,rows = render()
    path = HERE/"rigorous.csv"
    if opts.write_csv:
        path.write_bytes(data)
    elif opts.check and path.read_bytes()!=data:
        raise SystemExit("rigorous.csv differs from the regenerated proof bounds")
    worst = max(rows,key=lambda row:Q(row["bound_gap"]))
    print(len(rows),"certificates, largest gap",worst["bound_gap"],"at n",worst["n"],
          "with tolerances",worst["tolerances_deg"])

