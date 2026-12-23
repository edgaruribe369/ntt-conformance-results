"""Exact finite-majority policies. Costs and risks use arbitrary precision integers."""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb


@dataclass(frozen=True)
class Policy:
    error: Q
    mean: Q
    threshold: tuple  # continue iff |2r-t| <= threshold[t], with -1 meaning stop


@dataclass(frozen=True)
class Design:
    cost: Q
    early: Policy
    late: Policy
    late_probability: Q

    def mix(self, a, b):
        return a + self.late_probability * (b-a)

    @property
    def mean(self):
        return self.mix(self.early.mean, self.late.mean)

    @property
    def error(self):
        return self.mix(self.early.error, self.late.error)


def choose(n,k):
    return comb(n,k) if 0 <= k <= n else 0


class Problem:
    def __init__(self, n, d):
        if not (1 <= d <= n and n % 2 and d % 2):
            raise ValueError("Require odd n,d with 1 <= d <= n")
        self.n, self.d = n,d
        self.k = (n+d)//2
        self.l = (n-d)//2
        self.scale = 2*comb(n,self.k)
        self.rows = []
        self.fixed = []
        for t in range(2*self.l+1):
            row, error = [], 0
            for s in range(t%2, min(t,2*self.l-t)+1, 2):
                r = (s+t)//2
                a = comb(n-t,self.k-r)
                b = comb(n-t,self.l-r)
                assert a >= b > 0
                row.append((b,a+b,abs(s-1)//2,(s+1)//2))
                error += (2 if s else 1)*comb(t,r)*b
            self.rows.append(row)
            self.fixed.append(error)
        self.fixed.append(0)
        self.hull = []
        for t,e in enumerate(self.fixed):
            if self.hull and e == self.hull[-1][1]:
                continue
            while len(self.hull) >= 2:
                i,x = self.hull[-2]
                j,y = self.hull[-1]
                if (y-x)*(t-j) < (e-y)*(j-i):
                    break
                self.hull.pop()
            self.hull.append((t,e))
        self._memo = {}

    def fixed_design(self, target):
        """First eligible deterministic length and the lower convex envelope."""
        goal = target*self.scale
        count = next(t for t,e in enumerate(self.fixed) if e <= goal)
        for (i,x),(j,y) in zip(self.hull, self.hull[1:]):
            if y <= goal <= x:
                late = (x-goal)/Q(x-y)
                return count, i, j, late, i+late*(j-i)
        raise ValueError("Invalid error target")

    def solve(self, cost, late=False):
        """Bayes optimum at a rational price per read, on the two boundary urns."""
        key = cost,late
        if key in self._memo:
            return self._memo[key]
        if cost < 0:
            raise ValueError("Nonnegative price required")
        p,q = cost.numerator,cost.denominator
        child = [(0,0)]
        thresholds = [-1]*(self.n+1)
        for t in range(len(self.rows)-1,-1,-1):
            out = []
            stopped = False
            for j,(err,mass,l,r) in enumerate(self.rows[t]):
                e0,t0 = child[l]
                e1,t1 = child[r]
                reads = mass+t0+t1
                e = e0+e1
                gain = (err-e)*q - reads*p
                if gain > 0 or (late and gain == 0):
                    if stopped:
                        raise AssertionError("Continuation set is not an interval")
                    thresholds[t] = 2*j+(t%2)
                    out.append((e,reads))
                else:
                    stopped = True
                    out.append((err,0))
            out.append((0,0))  # outside the ambiguous band the sign is determined
            child = out
        e,t = child[0]
        ans = Policy(Q(e,self.scale), Q(t,self.scale), tuple(thresholds))
        self._memo[key] = ans
        return ans

    def design(self, target):
        """Find a supporting line and mix the two extremal policies exactly."""
        if not 0 <= target <= Q(1,2):
            raise ValueError("Target must lie in [0,1/2]")
        zero = self.solve(Q(0))
        if target == 0:
            return Design(Q(0),zero,zero,Q(0))
        a = Policy(Q(1,2),Q(0),(-1,)*(self.n+1))
        b = zero
        while True:
            cost = (a.error-b.error)/(b.mean-a.mean)
            early = self.solve(cost)
            if early.error == target:
                # Keep both extremal policies if an exact price tie occurs.
                late = self.solve(cost,True)
            elif early.error == a.error:
                assert early.mean == a.mean
                late = self.solve(cost,True)
            elif early.error > target:
                assert early.mean > a.mean
                a = early
                continue
            else:
                assert early.mean < b.mean
                b = early
                continue
            assert early.error >= target >= late.error
            assert early.error + cost*early.mean == late.error + cost*late.mean
            weight = ((early.error-target)/(early.error-late.error)
                      if early.error != late.error else Q(0))
            rule = Design(cost,early,late,weight)
            assert rule.error == target and 0 <= weight <= 1
            return rule


def evaluate(n, margin, thresholds):
    """Forward counts on all paths at a specified true composition.

    Returns exact error, expected reads, and the complete stopping distribution.
    Each ongoing prefix counted once can have many possible suffixes.
    """
    if not (1 <= abs(margin) <= n and margin % 2 and n % 2):
        raise ValueError("Expected an attainable nonzero odd margin")
    k = (n+margin)//2
    den = comb(n,k)
    stops = [0]*(n+1)
    err2 = 0
    active = {0:1}
    for t,cut in enumerate(thresholds):
        next_active = {}
        for r,mult in active.items():
            s = 2*r-t
            if abs(s) > cut:
                paths = mult*choose(n-t,k-r)
                stops[t] += paths
                if s*margin <= 0:
                    err2 += paths*(2 if s else 1)
            else:
                if t-r < n-k:
                    next_active[r] = next_active.get(r,0)+mult
                if r < k:
                    next_active[r+1] = next_active.get(r+1,0)+mult
        active = next_active
        if not active:
            break
    assert sum(stops) == den
    return (Q(err2,2*den), Q(sum(i*x for i,x in enumerate(stops)),den),
            tuple(Q(x,den) for x in stops))

