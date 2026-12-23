# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact finite checks for the transition from a 4/3 power to a quadratic cost.

Run python3 threshold.py > threshold-results.json. Python 3.12, no dependencies.
All geometry, probability and linear-algebra tests use integers or fractions.
Base-two logarithms use 60-digit decimal evaluation. The finite channels tested
are optimal for the constructed menus. Global threshold optimality is local
as delta tends to zero and requires the proof, not extrapolation from the data.
"""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations
import json


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def ball(x, b):
    return [x] + [x ^ (1 << j) for j in range(b)]


def perfect_codes(b):
    """All perfect partitions, branching on the first uncovered input."""
    n = 1 << b
    options = [ball(x, b) for x in range(n)]
    cells = [sum(1 << x for x in row) for row in options]

    def search(uncovered, centers):
        if not uncovered:
            yield centers
            return
        first = (uncovered & -uncovered).bit_length() - 1
        for y in options[first]:
            cell = cells[y]
            if cell & uncovered == cell:
                yield from search(uncovered ^ cell, centers | (1 << y))

    yield from search((1 << n)-1, 0)


def code_pairs(b):
    codes = list(perfect_codes(b))
    require(len(codes) == len(set(codes)), "duplicate partition")
    k, a = (1 << b)//(b+1), 1 << ((b-1)//2)
    sizes = Counter((x | y).bit_count() for x, y in combinations(codes, 2))
    require(min(sizes) == k+a, "minimum union size")
    return dict(b=b, perfect_codes=len(codes), unordered_pairs=sum(sizes.values()),
                pair_counts_by_union_size={str(i): sizes[i] for i in sorted(sizes)})


def vertex_three(support):
    """Test independence and strict positivity on a prescribed support."""
    m = len(support)
    rows = [[F(int((x ^ y).bit_count() <= 1)) for y in support] + [F(1)]
            for x in range(8)]
    for i in range(m):
        where = next((j for j in range(i, 8) if rows[j][i]), None)
        if where is None:
            return None
        rows[i], rows[where] = rows[where], rows[i]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j in range(8):
            if j != i and rows[j][i]:
                rows[j] = [u-rows[j][i]*v for u, v in zip(rows[j], rows[i])]
    if any(row[-1] for row in rows[m:]) or any(row[-1] <= 0 for row in rows[:m]):
        return None
    return tuple(row[-1] for row in rows[:m])


def all_three():
    # The bounded polytope of nonnegative exact covers has a vertex precisely
    # at each feasible point whose positive columns are independent. A menu
    # selects a face by forcing nonmembers to zero. Two integral vertices on
    # that face give a fractional endpoint by averaging.
    vertices = {}
    for mask in range(1, 256):
        support = [i for i in range(8) if mask >> i & 1]
        v = vertex_three(support)
        if v is not None:
            vertices[mask] = v
    require(set(vertices) == set(perfect_codes(3)), "three-bit vertex supports")
    require(all(all(u == 1 for u in v) for v in vertices.values()), "vertex weights")
    counts = Counter()
    for menu in range(256):
        vertex_count = sum((v & menu) == v for v in vertices)
        if vertex_count >= 2:
            counts[menu.bit_count()] += 1
    require(min(counts) == 4, "three-bit threshold")
    return dict(all_menus=256, integral_vertices=len(vertices), fractional_vertices=0,
                menus_admitting_fractional_endpoint_by_size={str(i): counts[i] for i in sorted(counts)})


def syndrome(x):
    value = 0
    while x:
        bit = x & -x
        value ^= bit.bit_length()
        x ^= bit
    return value


def construction(b):
    # Coordinate labels are 1,...,b. Take the distinguished label h=1.
    code = {x for x in range(1 << b) if syndrome(x) == 0}
    component = {0}
    for j in range(2, b, 2):
        triple = 1 | (1 << (j-1)) | (1 << ((j ^ 1)-1))
        component |= {x ^ triple for x in component}
    other = {x ^ 1 for x in component}
    require(component <= code and code.isdisjoint(other), "component")
    return code, component, other


def coefficient_test(b, code, left, right, rows, den):
    """Check a nonintegral cover against the polynomial support argument."""
    n, d = 1 << b, (b-1)//2
    # w = (1 - 1/den) 1_C + (1/den) 1_switched. Use a different reference
    # partition so this check does not presume it sits in the active menu.
    w = [den*int(x in code)-int(x in left)+int(x in right) for x in range(n)]
    require(all(sum(w[y] for y in row) == den for row in rows), "ball weights")
    poly = [(-1)**x.bit_count() * (w[x] - den*int((x ^ 2) in code)) for x in range(n)]
    # Boolean-lattice Moebius inversion yields the ordinary 0/1 coefficients.
    for j in range(b):
        bit = 1 << j
        for x in range(n):
            if x & bit:
                poly[x] -= poly[x ^ bit]
    require(max(x.bit_count() for x, c in enumerate(poly) if c) <= d, "degree")
    top = max((x for x, c in enumerate(poly) if c % den), key=int.bit_count)
    require(top.bit_count() == d, "nonintegral coefficient degree")
    sites = Counter(x & ~top for x, v in enumerate(w) if v % den)
    require(len(sites) == 1 << (b-d) and set(sites.values()) == {1}, "parallel faces")
    return dict(denominator=den, highest_nonintegral_degree=d,
                parallel_faces=len(sites), fractional_sites_per_face=1)


def dec(x):
    return D(x.numerator) / D(x.denominator)


def entropy(p):
    return -sum(dec(z)*dec(z).ln() for z in (p, 1-p) if z) / D(2).ln()


def evaluate(b, menu, rows, a, delta):
    n, s = 1 << b, b+1
    k = n//s
    stay = F(1, 2) + n*delta/(2*a)
    denom = 2*stay.denominator
    match = int(denom*stay)
    weights, totals = Counter(), Counter()
    unchanged = 0
    for x, row in enumerate(rows):
        if len(row) == 1:
            prob = (denom,)
        elif x in menu:
            prob = tuple(match if x == y else denom-match for y in row)
        else:
            prob = (denom//2, denom//2)
        require(sum(prob) == denom and min(prob) >= 0, "encoder row")
        for y, value in zip(row, prob):
            totals[y] += value
            weights[y, value] += 1
            unchanged += value * int(x == y)
    require(F(unchanged, n*denom) == F(1, s)+delta, "mean")
    require(Counter(totals.values()) == Counter({s*denom: k-a, s*denom//2: 2*a}),
            "output marginal")
    terms = Counter()
    for (y, value), count in weights.items():
        if value:
            terms[value, totals[y]] += count
    info = sum(D(c*v)*(D(n*v)/D(total)).ln() for (v, total), c in terms.items())
    info /= D(n*denom)*D(2).ln()
    ideal = D(k).ln()/D(2).ln() + D(2*a)/D(n)*(1-entropy(stay))
    require(abs(info-ideal) < D("1e-45"), "information formula")
    e = F(b, s)-delta
    unconstrained = D(b)-entropy(e)-dec(e)*D(b).ln()/D(2).ln()
    gap = info-unconstrained
    return dict(delta=str(delta), stay_on_fractional_centers=str(stay),
                fixed_menu_bits_decimal=format(info, ".24f"), excess_bits=float(gap),
                excess_over_delta_squared=float(gap/dec(delta)**2) if delta else None)


def verify_length(b):
    n, s = 1 << b, b+1
    k, a = n//s, 1 << ((b-1)//2)
    code, left, right = construction(b)
    switched = (code-left) | right
    menu = code | right
    require(len(code) == k and len(left) == len(right) == a, "sizes")
    rows = [[y for y in ball(x, b) if y in menu] for x in range(n)]
    for row in rows:
        require(sum(y in code for y in row) == sum(y in switched for y in row) == 1,
                "two perfect covers")
    require(sum(len(row) == 2 for row in rows) == s*a, "covered twice")
    require({x for x in menu if len(rows[x]) == 2} == left | right, "adjacent partners")
    checks = [coefficient_test(b, code, left, right, rows, v) for v in (2, 3)]
    points = [F(0), F(a, n), F(1, 2*n), F(1, 32*n), F(1, 65536*n)]
    cases = [evaluate(b, menu, rows, a, delta) for delta in points]
    limit = (D(n)/a-D(s*s)/(2*b))/D(2).ln()
    require(abs(D(str(cases[-1]['excess_over_delta_squared']))/limit-1) < D("1e-4"),
            "quadratic limit")
    return dict(b=b, words=n, perfect_menu=k, extra_layouts=a, threshold=k+a,
                fractional_centers=2*a, twice_covered_inputs=s*a,
                polynomial_checks=checks, limiting_excess_over_delta_squared=float(limit),
                channels=cases)


def report():
    with localcontext() as ctx:
        ctx.prec = 60
        return dict(scope="Uniform binary words, radius one, hidden distance. "
                          "Finite rates optimize a fixed switched menu. The proof gives "
                          "global optimality for sufficiently small positive delta only.",
                    arithmetic="Exact rational channel checks, logarithms evaluated at 60 decimal digits.",
                    all_three_bit_menus=all_three(),
                    all_pairs_of_perfect_codes=[code_pairs(b) for b in (3, 7)],
                    threshold_witnesses=[verify_length(b) for b in (3, 7, 15)])


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
