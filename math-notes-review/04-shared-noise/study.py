"""Finite moment and rare-mode comparisons, decimal arithmetic at 90 digits.

python3 -B study.py --check  tests and compares the saved CSVs
python3 -B study.py          tests and regenerates the saved CSVs
Only Python >=3.11 and standard library modules are needed.
"""
import csv
import io
import sys
import unittest
from decimal import Decimal as D, getcontext, ROUND_CEILING
from fractions import Fraction as Q
from pathlib import Path
from audit import B as exact_B, sign, witness, parity, walsh, norm, inner, SharedNoiseAudit

getcontext().prec = 90
BLOCKS = (1, 2, 4, 8, 12, 16, 24, 32, 48, 64)


def B(d, t):
    return 1 + ((1+t)**d-2)/D(2**(d-1))


def bounds(d, m, mu, v):
    assert 0 < mu < 1 and 0 <= v <= mu*(1-mu)
    if v == 0:
        return (B(d,mu)**m,)*2
    a, b = mu-v/(1-mu), mu+v/mu
    mass=v/((1-mu)**2+v)
    return ((1-mu/b)*B(d,D(0))**m+(mu/b)*B(d,b)**m,
            (1-mass)*B(d,a)**m+mass*B(d,D(1))**m)


def threshold(d, m, mu):
    """Numerical bracket only. Requires a crossing inside the feasible range."""
    lo, hi = D(0), mu*(1-mu)
    if bounds(d,m,mu,hi)[1] <= 1:
        return None
    assert B(d,mu) < 1
    for _ in range(240):
        mid=(lo+hi)/2
        if bounds(d,m,mu,mid)[1] > 1:
            hi=mid
        else:
            lo=mid
    assert bounds(d,m,mu,lo)[1] <= 1 <= bounds(d,m,mu,hi)[1]
    return (lo+hi)/2


def moment_rows():
    yield "d m mu variance low high critical_variance scaled_critical".split()
    for d in (2,3,4,6):
        mu=D(3)/(5*d)
        for m in BLOCKS:
            v0=threshold(d,m,mu)
            for v in (D(0),D("1e-9"),D("1e-6"),D(".0001"),D(".01")):
                lo,hi=bounds(d,m,mu,v)
                assert lo <= hi + D("1e-75")
                ratio=None if v0 is None else v0*B(d,D(1))**m/(1-mu)**2
                yield (d,m,mu,v,lo,hi,v0,ratio)


def rare(d,m,a,p):
    F,B1=B(d,a),B(d,D(1))
    N=(1-p)*F**m+p*B1**m
    assert F<=1
    dist=max(D(0),N-1)/B1**m
    assert dist<=p+D('1e-75')
    return (d,m,a,p,(1-F**m)/(B1**m-F**m),N,((1-p)*F+p*B1)**m,
            N*N,dist/2,dist,p*B1**m/N)


def rare_rows():
    yield ("d m a event_rate critical_rate shared_norm independent_norm second_moment "
           "best_probability_error best_sign_error tilted_event_rate").split()
    for d in (2,3,4,6):
        for m in BLOCKS:
            for p in (D('1e-3'), D('1e-6'), D('1e-9')):
                yield rare(d,m,D(3)/(5*d),p)


def trial_rows():
    yield "event_rate miss_at_10000 miss_at_million trials_for_95pct".split()
    for p in (D('1e-3'),D('1e-4'),D('1e-6'),D('1e-8'),D('1e-9')):
        n=int((D(".05").ln()/(1-p).ln()).to_integral_value(rounding=ROUND_CEILING))
        assert (1-p)**n <= D(".05") < (1-p)**(n-1)
        yield (p, (1-p)**10000, (1-p)**1000000, n)


def csvtext(rows):
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator="\n")
    for row in rows:
        out.writerow(["" if x is None else format(x,".12g") if isinstance(x,D)
                      else str(x) for x in row])
    return buf.getvalue()


class Study(unittest.TestCase):
    def test_witness_after_last_level_flips(self):
        d,m,t=2,2,Q(3,4)
        truth=SharedNoiseAudit().enumerate_signs(d,m,((t,Q(1)),))
        f=tuple(sign(i,d,m) for i in range(16))
        dual=tuple(witness(i,d,m)-2*parity(i,15) for i in range(16))
        delta=(norm(truth)-1-t**4/2)/Q(7,2)
        self.assertGreater(delta,t**4)
        self.assertLess(delta,t**3)
        self.assertEqual(max(map(abs,walsh(dual))),1)
        self.assertEqual(sum(map(abs,dual))/Q(16),Q(7,2))
        self.assertEqual(inner(dual,truth)-1,delta*Q(7,2))
        h=tuple(y-delta*z for y,z in zip(truth,f))
        self.assertEqual(norm(h),1)
        self.assertEqual(max(abs(x-y) for x,y in zip(h,truth)),delta)
        self.assertEqual([i for i,(x,y) in enumerate(zip(walsh(h),walsh(f))) if x*y<0],[15])

    def test_two_moment_degeneracy(self):
        for m in BLOCKS:
            for v in (D("0"),D(".16")):
                a,b=bounds(3,m,D(".2"),v)
                self.assertAlmostEqual(a,b)

    def test_independent_formula_by_exact_rationals(self):
        for d,m in ((2,3),(3,6),(4,10)):
            a,p=Q(3,5*d),Q(1,10**6)
            F,H=exact_B(d,a),exact_B(d,Q(1))
            entry=rare(d,m,D(3)/(5*d),D(".000001"))
            for q,t in zip(((1-p)*F**m+p*H**m, ((1-p)*F+p*H)**m),entry[5:7]):
                self.assertLess(abs(D(q.numerator)/q.denominator-t),D('1e-73'))

    def test_nontrivial_crossing(self):
        v=threshold(3,16,D(".2"))
        self.assertTrue(0<v<D("1e-6"))
        self.assertGreater(bounds(3,16,D(".2"),2*v)[1],1)
        self.assertLess(bounds(3,16,D(".2"),v/2)[1],1)


if __name__ == "__main__":
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Study)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise SystemExit(1)
    for name, rows in [("moments",moment_rows()),("rare",rare_rows()),("trials",trial_rows())]:
        path=Path(__file__).with_name(name+".csv")
        result=csvtext(rows)
        if "--check" in sys.argv:
            assert path.read_text(encoding="utf-8")==result,path
        else:
            path.write_text(result,encoding="utf-8")
        print(name, len(result.splitlines())-1, "rows")
