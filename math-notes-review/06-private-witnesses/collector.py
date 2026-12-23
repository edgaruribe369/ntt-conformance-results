"""Independent-pair private witnesses. Only the standard library is used."""
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from functools import cached_property
from math import comb, lcm, prod


def dec(x):
    if isinstance(x, Q):
        return D(x.numerator) / x.denominator
    return D(x)


def iid_bias(q):
    """The smaller p with 2p(1-p) = q. This is a display value."""
    if not 0 <= q <= Q(1, 2):
        raise ValueError("No such iid Bernoulli input")
    return (1 - (1 - 2 * dec(q)).sqrt()) / 2


def rounded_bias(m, bits):
    """Nearest grid point to iid_bias(1/m), ties up. Rational midpoint tests."""
    steps = 1 << bits
    lo, hi = 0, steps // 2
    while lo < hi:
        k = (lo + hi) // 2
        midpoint = Q(2 * k + 1, 2 * steps)
        if 2 * midpoint * (1 - midpoint) <= Q(1, m):
            lo = k + 1
        else:
            hi = k
    return Q(lo, steps)


def coupons(qs):
    """Aggregate first, followed by local coupons. The rest is idle."""
    g = prod(1 - q for q in qs)
    return (g,) + tuple(g * q / (1 - q) for q in qs)


def fixed_power(x, n, bits):
    """Approximate (x / 2**bits)**n, scaled down after every product."""
    unit = 1 << bits
    if n == 0 or x == unit:
        return unit
    acc = unit
    while n and x:
        if n & 1:
            acc = (acc * x) >> bits
        n >>= 1
        if n:
            x = (x * x) >> bits
    return 0 if n else acc


@dataclass(frozen=True)
class Collector:
    """Aggregate, m-1 regular local masses, one possibly weaker local mass."""
    m: int
    g: Q
    a: Q
    weak: Q

    @classmethod
    def paired(cls, m, q, theta=Q(1), single=False):
        if m < 2 or not (0 <= q < 1 and 0 <= theta <= 1):
            raise ValueError("Expected m >= 2, q in [0,1), theta in [0,1]")
        g = (1 - q) ** m
        a = g * q / (1 - q)
        return cls(m, g, a if single else theta * a, theta * a)

    @cached_property
    def groups(self):
        return ((self.g, 1), (self.a, self.m)) if self.a == self.weak else (
            (self.g, 1), (self.a, self.m - 1), (self.weak, 1))

    @cached_property
    def terms(self):
        """Coefficients c and rational bases x such that F(n) = sum c x**n."""
        den = lcm(*(p.denominator for p, _ in self.groups))
        terms = {den: 1}
        for p, count in self.groups:
            weight = int(p * den)
            updated = {}
            for j in range(count + 1):
                sign_binomial = (-1)**j * comb(count, j)
                for k, coeff in terms.items():
                    key = k - j * weight
                    updated[key] = updated.get(key, 0) + coeff * sign_binomial
            terms = updated
        if min(terms) < 0:
            raise ValueError("Coupon masses exceed one")
        return den, tuple((k, c) for k, c in terms.items() if c)

    def exact(self, n):
        """For small checks only. Denominators grow exponentially in n."""
        den, terms = self.terms
        return Q(sum(c * k**n for k, c in terms), den**n)

    def bounds(self, n, union=False, extra=0):
        """Rigorous rational bounds for F(n), or 1 - sum of miss probabilities."""
        if n < 0:
            raise ValueError("Negative attempt count")
        if not union and (n < self.m + 1 or not min(self.weak, self.a, self.g)):
            return Q(0), Q(0)
        bits = max(224, self.m + 2 * n.bit_length() + 90) + extra
        den, terms = self.terms
        if union:
            terms = [(den, 1)] + [(int((1 - p)*den), -c) for p, c in self.groups]
        total = plus = minus = 0
        for k, c in terms:
            x = (k << bits) // den
            total += c * fixed_power(x, n, bits)
            if k not in (0, den):
                if c < 0:
                    minus -= c
                else:
                    plus += c
        # Each power is biased down by at most 2n units, including input rounding.
        lo, hi = total - 2*n*minus, total + 2*n*plus
        return Q(lo, 1 << bits), Q(hi, 1 << bits)

    def cdf(self, n):
        lo, hi = self.bounds(n)
        return dec((lo + hi) / 2)

    def passes(self, n, target, union=False):
        for extra in (0, 128, 512, 2048):
            lo, hi = self.bounds(n, union, extra)
            if lo >= target:
                return True
            if hi < target:
                return False
        if n <= 10000:
            if union:
                return 1 - sum(c * (1-p)**n for p, c in self.groups) >= target
            return self.exact(n) >= target
        raise ArithmeticError("Threshold comparison unresolved")

    def poisson(self, t):
        return prod((1 - (-dec(p)*dec(t)).exp())**c for p, c in self.groups)

    def poisson_deadline(self, target):
        """Approximate Poisson mean solving F(t)=target, for complete support."""
        if not min(self.g, self.a, self.weak):
            return None
        with localcontext() as ctx:
            ctx.prec = 85
            y = dec(target)
            p = min(self.g, self.a, self.weak)
            count = sum(c for v, c in self.groups if v == p)
            t = -(1 - (y.ln()/count).exp()).ln() / dec(p)
            for _ in range(20):
                terms = [(dec(v), c, (-dec(v)*t).exp()) for v, c in self.groups]
                f = prod((1-z)**c for _, c, z in terms)
                slope = f * sum(c * v * z/(1-z) for v, c, z in terms)
                if abs(f-y) < D("1e-70"):
                    return t
                t += (y-f)/slope
        raise ArithmeticError("Poisson deadline did not converge")

    def deadline(self, target, union=False, hint=None):
        """First fixed count meeting the target. Hints never decide a pass."""
        if not (0 < target < 1):
            raise ValueError("Expected target in (0,1)")
        if not min(self.g, self.a, self.weak):
            return None
        if hint is None:
            if union:
                with localcontext() as ctx:
                    ctx.prec = 80
                    p = min(self.g, self.a, self.weak)
                    c = sum(k for v, k in self.groups if v == p)
                    hint = (dec(1-target)/c).ln() / (1-dec(p)).ln()
            else:
                hint = self.poisson_deadline(target)
        n = max(1, int(hint))
        step = 1
        if self.passes(n, target, union):
            hi = n
            while n-step > 0 and self.passes(n-step, target, union):
                hi = n-step
                step *= 2
            lo = max(0, n-step)
        else:
            lo = n
            while not self.passes(n+step, target, union):
                lo = n+step
                step *= 2
            hi = n+step
        while hi-lo > 1:
            mid = (lo+hi)//2
            if self.passes(mid, target, union):
                hi = mid
            else:
                lo = mid
        return hi

    def mean(self):
        if self.weak != self.a or self.a == 0:
            raise ValueError("Expected identical positive local masses")
        harmonic = sum(Q(1,j) for j in range(1, self.m+1))
        z = self.g / self.a
        # Beta(z,m+1) = (1/z) * product_{k=1}^m k/(z+k).
        beta = prod(Q(k)/(z+k) for k in range(1, self.m+1)) / z
        return (harmonic + beta) / self.a

