# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact finite contractions and critical joint norm and rank predictions.

Affine-amplitude utilities are reused from Postselection Bias in Stabilizer
Repeater Chains (Edgar Uribe, 2026, MIT).
"""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod


def affine_charts(n):
    """Yield each affine subspace as an origin and an ordered binary basis."""
    size = 1 << n
    for k in range(n + 1):
        for pivots in combinations(range(n), k):
            free = tuple(j for j in range(n) if j not in pivots)
            cells = tuple((i, j) for i, p in enumerate(pivots) for j in free if j > p)
            for fill in range(1 << len(cells)):
                rows = [1 << j for j in pivots]
                for bit, (i, j) in enumerate(cells):
                    if (fill >> bit) & 1:
                        rows[i] |= 1 << j
                linear_points = [0]
                for row in rows:
                    linear_points += [row ^ x for x in linear_points]
                used = set()
                for origin in range(size):
                    if origin in used:
                        continue
                    points = tuple(origin ^ x for x in linear_points)
                    used.update(points)
                    yield points, k


GAUSSIAN_UNITS = ((1, 0), (0, -1), (-1, 0), (0, 1))
ZERO = (0, 0)


def helper_kets(left, right):
    """Enumerate unnormalized bras and the squared norms of the kets."""
    for points, k in affine_charts(left + right):
        quadratic_cells = tuple(combinations(range(k), 2))
        for linear, quadratic in product(product(range(4), repeat=k),
                                         range(1 << len(quadratic_cells))):
            rows = [[ZERO] * (1 << right) for _ in range(1 << left)]
            for mask, point in enumerate(points):
                phase = sum(value for i, value in enumerate(linear) if (mask >> i) & 1)
                for i, (a, b) in enumerate(quadratic_cells):
                    if (quadratic >> i) & (mask >> a) & (mask >> b) & 1:
                        phase += 2
                rows[point & ((1 << left) - 1)][point >> left] = GAUSSIAN_UNITS[phase % 4]
            yield tuple(map(tuple, rows)), len(points)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def subtract(a, b):
    return a[0] - b[0], a[1] - b[1]


def multiply(a, b):
    return a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def matrix_product(left, right, mult=multiply):
    result = []
    for row in left:
        output = [ZERO] * len(right[0])
        for left_entry, right_row in zip(row, right):
            if left_entry == ZERO:
                continue
            for j, right_entry in enumerate(right_row):
                if right_entry != ZERO:
                    output[j] = add(output[j], mult(left_entry, right_entry))
        result.append(tuple(output))
    return tuple(result)


def algebraic_rank(rows, mult):
    matrix = [list(row) for row in rows]
    k = 0
    for col in range(len(matrix[0])):
        pivot = next((i for i in range(k, len(matrix)) if matrix[i][col] != ZERO), None)
        if pivot is None:
            continue
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        base = matrix[k][col]
        for i in range(k + 1, len(matrix)):
            factor = matrix[i][col]
            if factor == ZERO:
                continue
            matrix[i] = [subtract(mult(x, base), mult(y, factor))
                         for x, y in zip(matrix[i], matrix[k])]
        k += 1
    return k


def endpoint_class(matrix, q=2, mult=multiply):
    rank = algebraic_rank(matrix, mult)
    if rank == 0:
        return -1
    exponent = 0
    while rank > 1:
        assert rank % q == 0
        rank //= q
        exponent += 1
    return exponent


def generator_count(n, q=2):
    return prod(q**i + 1 for i in range(1, n+1))


def iso(n, k, q):
    value, remainder = divmod(prod(q**(2*(n-i))-1 for i in range(k)),
                              prod(q**(k-i)-1 for i in range(k)))
    assert remainder == 0
    return value


def swap(a, b, q):
    return {k: Fraction(iso(a, a-k, q)*iso(b, b-k, q)*q**(k*k)
                        * prod(q**(2*i)-1 for i in range(1, k+1)),
                        generator_count(a+b, q)) for k in range(min(a, b)+1)}


def ternary_helper_kets():
    """Enumerate all two-qutrit kets by affine supports in F_3^2."""
    affine_bases = [()] + [((1, j),) for j in range(3)]
    affine_bases += [((0, 1),), ((1, 0), (0, 1))]
    roots = ((1, 0), (-1, -1), (0, 1))
    for basis in affine_bases:
        k = len(basis)
        coordinates = tuple(product(range(3), repeat=k))
        used = set()
        quad = tuple(combinations_with_replacement(range(k), 2))
        for origin in product(range(3), repeat=2):
            if origin in used:
                continue
            support = [tuple((origin[i] + sum(u * row[i] for u, row in zip(x, basis))) % 3
                             for i in range(2)) for x in coordinates]
            used.update(support)
            for coeffs in product(range(3), repeat=k + len(quad)):
                linear, quadratic = coeffs[:k], coeffs[k:]
                rows = [[ZERO]*3 for _ in range(3)]
                for z, (a, b) in zip(coordinates, support):
                    phase = sum(c * u for c, u in zip(linear, z))
                    phase += sum(c * z[i] * z[j] for c, (i, j) in zip(quadratic, quad))
                    rows[a][b] = roots[phase % 3]
                yield tuple(map(tuple, rows)), len(support)


def eisenstein_multiply(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]-a[1]*b[1]


def norm_exponent(norm, q):
    assert norm.denominator == 1
    power = norm.numerator
    marks = 0
    while power > 1:
        assert power % q == 0
        power //= q
        marks += 1
    return marks


def direct(widths, q):
    if q == 2:
        ensembles = [tuple(helper_kets(a, b)) for a, b in zip(widths, widths[1:])]
        multiply_field = multiply
    else:
        assert q == 3 and all(b == 1 for b in widths)
        local = tuple(ternary_helper_kets())
        ensembles = [local] * (len(widths)-1)
        multiply_field = eisenstein_multiply
    for (a, b), group in zip(zip(widths, widths[1:]), ensembles):
        assert len(group) == q**(a+b)*generator_count(a+b, q)
        assert len({matrix for matrix, _ in group}) == len(group)
    # A product of normalized link EPR kets contributes q^{-sum(widths)}
    # to the squared norm. Scale by q^(total number of helper qudits).
    scale = Fraction(q)**sum(widths[1:-1])
    counts = Counter()
    for outcomes in product(*ensembles):
        matrix = outcomes[0][0]
        for local_matrix, _ in outcomes[1:]:
            matrix = matrix_product(matrix, local_matrix, multiply_field)
        rank = endpoint_class(matrix, q, multiply_field)
        if rank < 0:
            counts[-1, -1] += 1
            continue
        if q == 2:
            norm = sum(x*x+y*y for row in matrix for x, y in row)
        else:
            norm = sum(x*x-x*y+y*y for row in matrix for x, y in row)
        scaled = scale*norm/prod(n for _, n in outcomes)
        counts[norm_exponent(scaled, q), rank] += 1
    return counts


def conditional_marks(n, m, q):
    pgf = [Fraction(1)]
    for j in range(m+1, n+1):
        updated = [Fraction(0)]*(len(pgf)+1)
        for h, old in enumerate(pgf):
            updated[h] += old*Fraction(q**j, q**j+1)
            updated[h+1] += old*Fraction(1, q*(q**j+1))
        pgf = updated
    return tuple(pgf)


def exact_law(widths, q):
    state = Counter({(0, widths[0]): Fraction(1)})
    for a, b in zip(widths, widths[1:]):
        updated = Counter()
        for (h, j), weight in state.items():
            marks = conditional_marks(a+b, j+b, q)
            for k, p in swap(j, b, q).items():
                for step_marks, mark_weight in enumerate(marks):
                    updated[h+step_marks, k] += weight*p*mark_weight
        state = updated
    state[-1, -1] = 1 - sum(state.values())
    return state


def check_finite():
    for widths, q in (((1, 1, 1), 2), ((1, 1, 1, 1), 2), ((1, 1, 2), 2),
                      ((1, 2, 1), 2), ((1, 1, 1), 3)):
        counts = direct(widths, q)
        total = sum(counts.values())
        empirical = {key: Fraction(count, total) for key, count in counts.items()}
        assert empirical == exact_law(widths, q)
        assert sum(q**h*p for (h, k), p in empirical.items() if h >= 0) == 1
        print("finite", q, widths, sorted((key, str(prob)) for key, prob in empirical.items()),
              flush=True)


def minus_product(q, n):
    return prod(1-Fraction(1, q**i) for i in range(1, n+1))


def plus_product(q, x, n):
    if n == -1:
        return 1/(1+x)
    return prod(1+x*Fraction(1, q**i) for i in range(1, n+1))


def decimal_fraction(value):
    return Decimal(value.numerator)/Decimal(value.denominator)


def critical_pgf(q, z, t, modes=20):
    """Critical joint sub-PGFs from the hypoexponential entrance process."""
    x = z/q
    constant = plus_product(q, 1, 300)/plus_product(q, x, 300)
    rate = [(q**r-x*Fraction(1, q**r))/(q-1) for r in range(modes)]
    scale = [(-t*decimal_fraction(mu)).exp() for mu in rate]
    result = [Decimal(0)]*modes
    for r, mu in enumerate(rate):
        for k in range(r+1):
            h = r-k
            coefficient = (constant*(-1)**h*Fraction(q)**(-(h*(h-1)//2))
                           *plus_product(q, x, r+k-1)*(1+x*Fraction(1, q**(2*r)))
                           / (minus_product(q*q, k)*minus_product(q, h)))
            result[k] += decimal_fraction(coefficient)*scale[r]
    return result


def truncation_bound(q, modes):
    """Bound all omitted weights at t=1 uniformly for z in [0, 1]."""
    # |C_{r,k}(z)| <= 108 from Pi_infty < 3, phi_q >= 1/4,
    # phi_q2 >= 2/3, and P_{r+k-1}(z/q) <= 3.
    # mu_r >= q^{r-1} for r >= 1 and exp(-v) <= 20! v^{-20}.
    ratio = Fraction(1, q**20)
    modes_error = 108*factorial(20)*ratio**(modes-1) * (
        Fraction(modes+1, 1-ratio) + ratio/(1-ratio)**2
    )
    # The retained ratio Pi_300 / P_300 has at most this relative error.
    products_error = 108*modes*(modes+1)*Fraction(q)**-300/(q-1)
    return modes_error+products_error


def check_critical():
    with localcontext() as ctx:
        ctx.prec = 60
        for q, target in ((2, Decimal("0.81338512540699")), (3, Decimal("0.873977610106"))):
            x = Decimal("0.000000001")
            assert truncation_bound(q, 20) < Fraction(1, 10**80)
            value_zero = critical_pgf(q, Fraction(0), Decimal(1))
            near_zero = critical_pgf(q, Fraction(x), Decimal(1))
            value_one = critical_pgf(q, Fraction(1), Decimal(1))
            midpoint = (sum(near_zero)-sum(value_zero))/x
            slack = Decimal("1e-45")
            lower_difference = (midpoint - x - slack).quantize(
                Decimal("1e-10"), rounding=ROUND_FLOOR
            )
            upper_difference = (midpoint + slack).quantize(
                Decimal("1e-10"), rounding=ROUND_CEILING
            )
            assert abs(sum(value_one)-target) < Decimal("1e-12")
            # At z=x all PGF coefficients are nonnegative and sum to at most one.
            # This bounds the true probability of exactly one mark in an interval.
            print("critical", q, "no-mark probability", f"{sum(value_zero):.12f}",
                  "one-mark bracket", f"({lower_difference:.10f},{upper_difference:.10f})",
                  "no-mark+entangled", f"{sum(value_zero[1:]):.12f}",
                  "nonzero", f"{sum(value_one):.12f}")


if __name__ == "__main__":
    check_finite()
    check_critical()
    print("PASS joint norm and rank laws")
