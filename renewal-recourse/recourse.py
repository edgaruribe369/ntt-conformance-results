# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact renewal-bridge calculations. Python 3.10+. No network calls."""
from fractions import Fraction
from math import isqrt


def require(ok, message):
    if not ok:
        raise ValueError(message)


def optimum(slack):
    """Return exact fraction retained and number of certifying cuts.

    For zero slack the limiting value uses increasingly many cuts.
    Accept a Fraction, integer or rational string to avoid float rounding.
    """
    s = Fraction(slack)
    require(0 <= s <= 1, 'slack must be in [0,1]')
    if s == 0:
        return Fraction(0), None
    threshold = (1+s)**2 / (2*s)
    m = isqrt(threshold.numerator // threshold.denominator)
    if m*(m+1) < threshold:
        m += 1
    return (m-1)*s + (1+s)**2/(2*m) - s*s, m-1


def triangular(x):
    return x*(x+1)//2


def grid_bound(M, d):
    """Exact maximum number of retained pairs out of M*M, and optimal cuts."""
    require(type(M) is int and type(d) is int and M >= 1 and 0 <= d <= M,
            'need positive integer M, integer d in [0,M]')
    candidates = []
    for n in range(M + 1):
        if n * d > M:
            break
        length, extra = divmod(M+d, n+1)
        if length < 1:
            break
        total = n*d*M + (n+1)*triangular(length) + extra*(length+1)
        candidates.append((total - 2*triangular(d), n))
    retained, n = min(candidates)
    length, extra = divmod(M+d, n+1)
    cuts = tuple(j*length + min(j,extra) - d for j in range(1,n+1))
    require(all(0 <= c <= M-d for c in cuts), 'infeasible cuts')
    return retained, cuts


class Latest:
    """Range [lo,hi] maximum with increments via lazy propagation."""
    def __init__(self, m):
        self.end = m
        self.top = [0]*(4*(m+1))
        self.lazy = self.top.copy()

    def query(self, lo, hi, add=0):
        def visit(pos, a, b):
            if lo <= a and b <= hi:
                self.top[pos] += add
                self.lazy[pos] += add
                return self.top[pos]
            c = (a+b)//2
            ans = 0
            if lo <= c:
                ans = visit(2*pos, a, c)
            if hi > c:
                ans = max(ans, visit(2*pos+1, c+1, b))
            self.top[pos] = self.lazy[pos] + max(self.top[2*pos], self.top[2*pos+1])
            return self.lazy[pos] + ans
        return visit(1,0,self.end)


def plan(M, d, heavy='left'):
    """Return a table sending old slot pairs to feasible new slot pairs.

    Keep the heavy cohort fixed. All M² inputs have equal weight. The
    extra certificate takes the new left phase. No randomness is needed.
    """
    require(heavy in ('left','right'), 'heavy must be left or right')
    bound, cuts = grid_bound(M,d)
    loads = Latest(M-d)
    out = {}
    for j in range(M):
        for i in range(min(M,j+d+1)):
            a,b = max(0, i-d+1),min(M-d,j)
            if a <= b:
                if loads.query(a,b) >= d*M:
                    continue
                loads.query(a,b,1)
            out[i,j] = (i,j)
    require(len(out) == bound, 'interval packing missed cut bound')
    rejected = [(i,j) for i in range(M) for j in range(M) if (i,j) not in out]
    by_right = sorted(rejected,key=lambda x:x[1])
    for left, right in zip(rejected,by_right):
        out[left if heavy == 'left' else right] = (left[0],right[1])
    return out


def checked_plan(M, d, heavy='left'):
    out = plan(M,d,heavy)
    kept = 0
    first,second = [0]*M,[0]*M
    for i in range(M):
        for j in range(M):
            u,v = out[i,j]
            require(0 <= u < M and 0 <= v < M and u-v <= d, 'boundary violation')
            require(u==i if heavy == 'left' else v==j, 'heavy phase changed')
            first[u] += 1
            second[v] += 1
            kept += (u,v)==(i,j)
    require(first==second==[M]*M, 'nonuniform updated marginals')
    bound,cuts = grid_bound(M,d)
    require(kept==bound, 'unexpected retention count')
    return Fraction(kept,M*M)


def conservative_slots(M, slack):
    """For continuous phases, choose a discrete plan safe with arbitrary jitter."""
    s = Fraction(slack)
    require(type(M) is int and M>=1 and 0<=s<=1, 'invalid discretization')
    d = int(M*s)-1
    require(d>=0,'choose M >= 1/slack or use the zero-slack coupling')
    return d


def merge_cost(unchanged, moved_count=0):
    """Exact recourse, no slack. Rows = old phase labels, columns = new chains.

    The input counts unchanged targets only. Each moved certificate has
    disjoint old and new windows. Distinct old phases are independent.
    """
    require(type(moved_count) is int and moved_count>=0, 'moved count')
    if not unchanged:
        return moved_count
    require(all(len(row)==len(unchanged[0]) for row in unchanged), 'rectangle')
    require(all(type(x) is int and x>=0 for row in unchanged for x in row), 'counts')
    return moved_count + sum(sum(col)-max(col) for col in zip(*unchanged))
