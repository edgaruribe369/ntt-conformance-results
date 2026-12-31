# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Enumerate forced-ket contractions by binary and ternary affine quadratic amplitudes."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import prod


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


def exact_contractions(widths, left_active=None, check_born=True):
    """Directly contract each uniform ket tuple, including zero outcomes."""
    if left_active is None:
        left_active = widths[0]
    ensembles = [tuple(helper_kets(a, b)) for a, b in zip(widths, widths[1:])]
    for (a, b), group in zip(zip(widths, widths[1:]), ensembles):
        assert len(group) == 2**(a+b) * generator_count(a+b)
        assert len({matrix for matrix, _ in group}) == len(group)
    count = Counter()
    weighted = Counter()
    scaled_second = Fraction(0)
    # The first left bundle has only left_active EPR pairs.
    # Its other coordinates are the fixed local ket |0>.
    initial_norm = 1 << (sum(widths) - widths[0] + left_active)
    basis_tuples = prod(generator_count(a+b) for a, b in zip(widths, widths[1:]))
    norm_scale = prod(2**(a+b) for a, b in zip(widths, widths[1:]))
    for outcomes in product(*ensembles):
        matrix = outcomes[0][0][:(1 << left_active)]
        for helper_matrix, _ in outcomes[1:]:
            matrix = matrix_product(matrix, helper_matrix)
        rank = endpoint_class(matrix)
        count[rank] += 1
        if rank >= 0 and check_born:
            norm = sum(x*x+y*y for row in matrix for x, y in row)
            branch_probability = Fraction(norm, initial_norm * prod(n for _, n in outcomes))
            weighted[rank] += branch_probability / basis_tuples
            scaled_second += (branch_probability * norm_scale)**2
    if check_born:
        assert sum(weighted.values()) == 1
        assert norm_scale * basis_tuples == prod(len(group) for group in ensembles)
    return count, weighted, scaled_second / sum(count.values())


def iso(n, k, q):
    value, remainder = divmod(prod(q**(2*(n-i))-1 for i in range(k)),
                              prod(q**(k-i)-1 for i in range(k)))
    assert remainder == 0
    return value


def swap(a, b, q):
    return {k: Fraction(iso(a, a-k, q)*iso(b, b-k, q)*q**(k*k)
                        * prod(q**(2*i)-1 for i in range(1, k+1)),
                        generator_count(a+b, q)) for k in range(min(a, b)+1)}


def survival(left_width, rank, right_width, q):
    return Fraction(1 + Fraction(1, q**(left_width+right_width+1)),
                    1 + Fraction(1, q**(rank+right_width+1)))


def chain_mass(widths, left_active, q, force=True):
    alive = Counter({left_active: Fraction(1)})
    for a, b in zip(widths, widths[1:]):
        new = Counter()
        for j, mass in alive.items():
            retained = survival(a, j, b, q) if force else 1
            for r, probability in swap(j, b, q).items():
                new[r] += mass * retained * probability
        alive = new
    return alive


def check_amplitudes():
    cases = (((1, 1), 0), ((1, 1), 1), ((1, 1, 1), 1), ((1, 1, 1, 1), 1),
             ((2, 1), 0), ((2, 1), 1), ((2, 1), 2),
             ((2, 2), 1), ((1, 2, 1), 1), ((1, 1, 2), 1))
    for widths, left_active in cases:
        counts, born, second = exact_contractions(widths, left_active)
        total = sum(counts.values())
        alive = {j: Fraction(value, total) for j, value in counts.items() if j >= 0}
        assert alive == chain_mass(widths, left_active, 2)
        assert born == chain_mass(widths, left_active, 2, force=False)
        if left_active == widths[0]:
            factors = [Fraction(1, 2**b) for b in widths]
            divisor = 2 * prod(1 + a*b for a, b in zip(factors, factors[1:]))
            expected_second = (prod(1 + a for a in factors)
                               + prod(1 - a for a in factors)) / divisor
            assert second == expected_second, (widths, left_active, second, expected_second)
        print("direct", widths, left_active, dict(sorted(counts.items())),
              "nonzero", sum(alive.values()),
              "given nonzero", {j: mass/sum(alive.values()) for j, mass in alive.items()},
              "Born", dict(born), "scaled norm second moment", second, flush=True)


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


def check_ternary_direct():
    kets = tuple(ternary_helper_kets())
    assert len(kets) == 360 and len({matrix for matrix, _ in kets}) == 360
    counts = Counter()
    born = Counter()
    scaled_second = Fraction(0)
    for (left, left_norm), (right, right_norm) in product(kets, repeat=2):
        tensor = matrix_product(left, right, eisenstein_multiply)
        rank = endpoint_class(tensor, 3, eisenstein_multiply)
        counts[rank] += 1
        if rank >= 0:
            norm = sum(x*x-x*y+y*y for row in tensor for x, y in row)
            branch_probability = Fraction(norm, 27*left_norm*right_norm)
            born[rank] += branch_probability / 40**2
            scaled_second += (81 * branch_probability)**2
    alive = {j: Fraction(c, 360**2) for j, c in counts.items() if j >= 0}
    assert alive == chain_mass((1, 1, 1), 1, 3)
    assert born == chain_mass((1, 1, 1), 1, 3, force=False)
    assert scaled_second / 360**2 == Fraction(27, 25)
    print("direct qutrit", dict(sorted(counts.items())), "nonzero", sum(alive.values()),
          "given nonzero one pair", alive[1]/sum(alive.values()), "Born", dict(born),
          "scaled norm second moment", scaled_second / 360**2)


def critical_rates(j, q):
    departure = (q**j - Fraction(1, q**j)) / (q-1)
    kill = Fraction(1, q**(j+1))
    return departure, departure + kill


def exact_decimal(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


def hypoexponential_survival(rates, t):
    answer = Decimal(0)
    for a in rates:
        weight = prod(b / (b-a) for b in rates if b != a)
        answer += exact_decimal(weight) * (-t*exact_decimal(a)).exp()
    return answer


def truncation(q, top, t):
    """Survival and joint EPR probability for critical process started at top."""
    rates = [critical_rates(j, q) for j in range(top+1)]
    with localcontext() as context:
        context.prec = 70
        survival = Decimal(0)
        positive = Decimal(0)
        hit_probability = Fraction(1)
        sticks = Decimal(0)
        actual_rates = []
        for j in range(top, -1, -1):
            lam, mu = rates[j]
            actual_rates.append(mu)
            next_sticks = hypoexponential_survival(actual_rates, t)
            mass = exact_decimal(hit_probability) * (next_sticks - sticks)
            survival += mass
            if j > 0:
                positive += mass
            hit_probability *= lam / mu
            sticks = next_sticks
        return +survival, +positive


def finite_width(q, b, n):
    """Iterate the substochastic exact kernel by matrix squaring."""
    with localcontext() as context:
        context.prec = 70
        rows = [[exact_decimal(p * survival(b, j, b, q)) for p in swap(j, b, q).values()]
                for j in range(b+1)]
        mass = [Decimal(0)] * b + [Decimal(1)]
        while n:
            if n % 2:
                mass = [sum(mass[j]*rows[j][k] for j in range(k, b+1))
                        for k in range(b+1)]
            n //= 2
            if n:
                rows = [[sum(rows[j][i]*rows[i][k] for i in range(k, j+1))
                         for k in range(j+1)] for j in range(b+1)]
        return +sum(mass), +sum(mass[1:])


def check_critical():
    top = 42
    t = Decimal(1)
    for q in (2, 3):
        # Missing early clocks only delay evolution. Account separately for
        # the chance of killing before arrival at the truncation level.
        missing_mean = Fraction(q, q-1) * Fraction(1, q**top)
        missing_kill = Fraction(1, q*q-1) * Fraction(1, q**(2*top))
        survival_err = critical_rates(0, q)[1] * missing_mean + missing_kill
        positive_err = critical_rates(1, q)[1] * missing_mean + missing_kill
        assert max(survival_err, positive_err) < Fraction(1, 10**12)
        surviving, positive = truncation(q, top, t)
        small_s, small_p = truncation(q, 32, t)
        assert abs(surviving-small_s) < Decimal("1e-9")
        assert abs(positive-small_p) < Decimal("1e-9")
        print("critical", q, "alive", f"{surviving:.11f}", "positive joint",
              f"{positive:.11f}", "positive conditional", f"{positive/surviving:.11f}")
        for b in (4, 8, 12):
            alive_b, pos_b = finite_width(q, b, q**b)
            print("finite", q, b, f"{alive_b:.11f}", f"{pos_b:.11f}",
                  f"{pos_b/alive_b:.11f}")
        assert abs(alive_b-surviving) < Decimal("0.001")
        assert abs(pos_b-positive) < Decimal("0.001")


if __name__ == "__main__":
    check_amplitudes()
    check_ternary_direct()
    check_critical()
    print("PASS direct finite contractions and critical numerical checks")
