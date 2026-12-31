# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact tableau checks and deterministic numerical checks for the repeater law."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod


def echelon(rows, width, q):
    rows = [list(row) for row in rows]
    pivots = []
    for col in range(width):
        pivot = next((i for i in range(len(pivots), len(rows))
                      if rows[i][col] % q), None)
        if pivot is None:
            continue
        k = len(pivots)
        rows[k], rows[pivot] = rows[pivot], rows[k]
        scale = pow(rows[k][col] % q, -1, q)
        rows[k] = [value * scale % q for value in rows[k]]
        for i, row in enumerate(rows):
            if i == k:
                continue
            factor = row[col]
            rows[i] = [(value - factor * base) % q for value, base in zip(row, rows[k])]
        pivots.append(col)
    return rows[:len(pivots)], pivots


def kernel(rows, width, q):
    reduced, pivots = echelon(rows, width, q)
    basis = []
    for free in sorted(set(range(width)) - set(pivots)):
        vector = [0] * width
        vector[free] = 1
        for row, pivot in zip(reduced, pivots):
            vector[pivot] = -row[free] % q
        basis.append(vector)
    return basis


def subspaces(width, q):
    for dimension in range(width + 1):
        for pivots in combinations(range(width), dimension):
            free = sorted(set(range(width)) - set(pivots))
            cells = [(i, j) for i, pivot in enumerate(pivots) for j in free if j > pivot]
            for choices in product(range(q), repeat=len(cells)):
                rows = [[0] * width for _ in pivots]
                for i, pivot in enumerate(pivots):
                    rows[i][pivot] = 1
                for (i, j), value in zip(cells, choices):
                    rows[i][j] = value
                yield rows, pivots


def lagrangians(n, q):
    """Enumerate by X projection and its symmetric pairing."""
    for projection, pivots in subspaces(n, q):
        vertical = [[0] * n + v for v in kernel(projection, n, q)]
        cells = list(combinations_with_replacement(range(len(pivots)), 2))
        for choices in product(range(q), repeat=len(cells)):
            lifts = [[0] * n for _ in pivots]
            for (i, j), value in zip(cells, choices):
                lifts[i][pivots[j]], lifts[j][pivots[i]] = value, value
            yield [x + z for x, z in zip(projection, lifts)] + vertical


def link_state(link_widths, left_active):
    """Stabilizer for link widths with an optional loss on the first link."""
    halves = []
    start = 0
    for width in link_widths:
        halves.append((list(range(start, start + width)),
                       list(range(start + width, start + 2 * width))))
        start += 2 * width
    n = start
    rows = []
    for link, (left, right) in enumerate(halves):
        active = left_active if link == 0 else len(left)
        for j, (a, b) in enumerate(zip(left, right)):
            if j < active:
                displacement, phase = [0] * (2*n), [0] * (2*n)
                displacement[a] = displacement[b] = 1
                phase[n+a], phase[n+b] = 1, -1
                rows.extend((displacement, phase))
            else:
                for site in (a, b):
                    phase = [0] * (2*n)
                    phase[n+site] = 1
                    rows.append(phase)
    repeaters = [right + next_left for (_, right), (next_left, _) in zip(halves, halves[1:])]
    endpoints = halves[0][0], halves[-1][1]
    assert len(rows) == n
    return rows, repeaters, endpoints


def endpoint_yield(initial, repeaters, endpoints, bases, q):
    """Project the original global tableau directly at every measured node."""
    n = len(initial)
    membership = []
    for sites, basis in zip(repeaters, bases):
        columns = sites + [n + i for i in sites]
        tests = kernel(basis, len(columns), q)
        restrictions = [[row[i] for i in columns] for row in initial]
        for test in tests:
            membership.append([sum(x * y for x, y in zip(row, test)) % q for row in restrictions])
    retained = kernel(membership, n, q)
    left, right = endpoints
    columns = left + right + [n + i for i in left + right]
    post = [[sum(c * row[i] for c, row in zip(coefficients, initial)) % q
             for i in columns] for coefficients in retained]
    rows, _ = echelon(post, len(columns), q)
    assert len(rows) == len(left) + len(right)
    right_slice = slice(len(left), len(left) + len(right))
    right_z_slice = slice(2 * len(left) + len(right), len(columns))
    _, nonlocal_rank = echelon([row[right_slice] + row[right_z_slice] for row in rows],
                              2 * len(right), q)
    local_dimension = len(rows) - len(nonlocal_rank)
    return len(left) - local_dimension


def iso(n, k, q):
    numerator = prod(q**(2*(n-i))-1 for i in range(k))
    denominator = prod(q**(k-i)-1 for i in range(k))
    result, remainder = divmod(numerator, denominator)
    assert not remainder
    return result


def lag_count(n, q):
    return prod(q**j+1 for j in range(1, n+1))


def symplectic(n, q):
    return q**(n*n) * prod(q**(2*j)-1 for j in range(1, n+1))


def transition(j, b, q):
    weights = {k: Fraction(iso(j, j-k, q) * iso(b, b-k, q) * symplectic(k, q),
                           lag_count(j+b, q)) for k in range(min(j, b)+1)}
    assert sum(weights.values()) == 1
    return weights


def chain_distribution(widths, start, q):
    weights = {start: Fraction(1)}
    for width in widths:
        updated = Counter()
        for j, mass in weights.items():
            for k, probability in transition(j, width, q).items():
                updated[k] += mass * probability
        weights = updated
    return weights


def check_tableaus():
    examples = ((2, (1, 1), 1), (3, (1, 1), 1), (5, (1, 1), 1),
                (2, (2, 2), 0), (2, (2, 2), 1), (2, (2, 2), 2),
                (3, (2, 1), 1), (2, (1, 1, 1, 1), 1),
                (3, (1, 1, 1), 1))
    for q, widths, start in examples:
        initial, repeaters, endpoints = link_state(widths, start)
        bases_per_node = [tuple(lagrangians(len(sites), q)) for sites in repeaters]
        observed = Counter(endpoint_yield(initial, repeaters, endpoints, bases, q)
                           for bases in product(*bases_per_node))
        total = prod(len(bases) for bases in bases_per_node)
        assert total == sum(observed.values())
        measured = {j: Fraction(count, total) for j, count in observed.items()}
        model = chain_distribution(widths[1:], start, q)
        assert all(measured.get(j, 0) == model.get(j, 0)
                   for j in measured.keys() | model.keys()), (q,widths,start,measured,model)
        print('tableau', q, widths, start, total,
              tuple((j, str(p)) for j, p in sorted(measured.items())), flush=True)


def gaussian_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def gaussian_multiply(a, b):
    return a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def gaussian_norm(a):
    return a[0]*a[0] + a[1]*a[1]


def helper_eigenvectors(basis):
    """Gaussian-integer eigenvectors for a two-qubit Pauli basis."""
    operators = []
    for row in basis:
        shift = sum(bit << i for i, bit in enumerate(row[:2]))
        phase_mask = sum(bit << i for i, bit in enumerate(row[2:]))
        phases = ((1,0), (0,1), (-1,0), (0,-1))
        phase = phases[(shift & phase_mask).bit_count() % 4]
        operators.append((shift, phase_mask, phase))
    for signs in product((-1, 1), repeat=2):
        for source in range(4):
            state = [(int(i == source), 0) for i in range(4)]
            for sign, (shift, phase_mask, phase) in zip(signs, operators):
                updated = state.copy()
                for i, value in enumerate(state):
                    inversion = (-1)**((i & phase_mask).bit_count())
                    real, imaginary = gaussian_multiply(phase, value)
                    shifted = sign*inversion*real, sign*inversion*imaginary
                    updated[i ^ shift] = gaussian_add(updated[i ^ shift], shifted)
                state = updated
            norm = sum(map(gaussian_norm, state))
            if norm:
                conjugate = [(real,-imaginary) for real, imaginary in state]
                matrix = [[conjugate[left + 2*right] for right in range(2)] for left in range(2)]
                yield matrix, norm
                break
        else:
            raise AssertionError("Every independent character has a basis vector")


def check_outcome_tensors():
    """Multiply two repeater outcome matrices for every binary basis tuple."""
    bases = [tuple(helper_eigenvectors(labels)) for labels in lagrangians(2,2)]
    counts = Counter()
    for first, second in product(bases, repeat=2):
        yields = set()
        probability = Fraction(0)
        for (a, norm_a), (b, norm_b) in product(first, second):
            tensor = [[gaussian_add(gaussian_multiply(a[i][0], b[0][j]),
                                    gaussian_multiply(a[i][1], b[1][j])) for j in range(2)]
                      for i in range(2)]
            norm = sum(gaussian_norm(value) for row in tensor for value in row)
            probability += Fraction(norm, 8 * norm_a * norm_b)
            if norm:
                main = gaussian_multiply(tensor[0][0], tensor[1][1])
                opposite = gaussian_multiply(tensor[0][1], tensor[1][0])
                yields.add(int(main != opposite))
        assert probability == 1 and len(yields) == 1
        counts[yields.pop()] += 1
    assert counts == {0: 189, 1: 36}
    print('tensor check: all 225 two-helper basis tuples and their outcomes')


def rate(j, q):
    return Fraction(q**(2*j)-1, (q-1)*q**j)


def check_rates_and_bounds():
    for q in (2, 3, 5):
        for b in range(1, 12):
            for j in range(1, b+1):
                p = transition(j, b, q)
                diagonal = prod(1-Fraction(1, q**i) for i in range(b-j+1,b+1))
                diagonal /= prod(1+Fraction(1, q**i) for i in range(b+1,b+j+1))
                assert p[j] == diagonal
                assert 1-p[j] >= Fraction(1, q**(b-j+1))
                for d in range(1, j+1):
                    incidence = Fraction(iso(j, d, q)*lag_count(j+b-d, q), lag_count(j+b, q))
                    assert sum(p.get(k, 0) for k in range(j-d+1)) <= incidence
                one = Fraction(q**(2*j)-1, (q-1)*(q**(b+j)+1))
                assert 1-p[j] <= one


def expected_scaled_lifetime(b, q):
    times = [Fraction(0)]
    for j in range(1, b+1):
        probabilities = transition(j, b, q)
        times.append((1+sum(probabilities[k]*times[k] for k in range(j)))
                     / (1-probabilities[j]))
    return times[b]/q**b


def decimal_value(value):
    return Decimal(value.numerator)/Decimal(value.denominator)


def minus_product(q, n):
    return prod(1 - Fraction(1, q**i) for i in range(1, n+1))


def plus_product(q, n):
    return prod(1 + Fraction(1, q**i) for i in range(1, n+1))


def character(q, r, j):
    if j < r:
        return Fraction(0)
    return (minus_product(q, j) * plus_product(q, j)
            / (minus_product(q, j-r) * plus_product(q, j+r)))


def series_coefficient(q, j, k):
    offset = j-k-1
    extra = Fraction(1, q**(2*j))
    numerator = (-1)**offset * plus_product(q, j+k) * (1+extra)
    denominator = minus_product(q*q, k) * minus_product(q, offset) * (1-extra)
    return numerator / (denominator * q**(offset*(offset+1)//2))


def exact_chain(widths, q):
    distribution = {widths[0]: Fraction(1)}
    for b in widths[1:]:
        updated = Counter()
        for rank, mass in distribution.items():
            for new_rank, probability in transition(rank, b, q).items():
                updated[new_rank] += mass * probability
        distribution = updated
    return distribution


def check_transform_and_comparison():
    for q, a, b in product((2, 3, 5), range(5), range(5)):
        row = transition(a, b, q)
        for r in range(min(a, b)+2):
            transform = sum(mass * character(q, r, j) for j, mass in row.items())
            assert transform == character(q, r, a) * character(q, r, b)
        if a <= b:
            ratios = []
            for loss in range(a+1):
                rank = a-loss
                kernel_count = prod(Fraction(q**(a-i)-1, q**(loss-i)-1)
                                    for i in range(loss))
                maps = kernel_count * prod(q**b-q**i for i in range(rank))
                rectangular_mass = Fraction(maps, q**(a*b))
                ratio = plus_product(q, b)*plus_product(q, a)
                ratio /= plus_product(q, rank)*plus_product(q, a+b)
                assert row[rank] == rectangular_mass * ratio
                ratios.append(ratio)
            assert ratios == sorted(ratios)
    for q, widths in product((2, 3, 5), ((2, 2, 2), (3, 2, 4), (1, 2, 3, 4), (4,), (0, 3, 4))):
        direct = exact_chain(widths, q)
        for k in range(min(widths)+1):
            tail = sum(series_coefficient(q, j, k) * prod(character(q, j, b) for b in widths)
                       for j in range(k+1, min(widths)+1))
            assert tail == sum(mass for j, mass in direct.items() if j > k)
        assert all(exact_chain(order, q) == direct for order in set(permutations(widths)))
    assert exact_chain((1, 2, 3), 2)[1] == Fraction(28, 51)


def check_explicit_error():
    with localcontext() as context:
        context.prec = 65
        for q, b in ((2, 5), (2, 9), (3, 6)):
            widths = (b, b+1, b+3)
            normalized_time = sum(Fraction(1, q**width) for width in widths)
            for j in range(1, b+3):
                finite = prod(character(q, j, width) for width in widths)
                reference = (-decimal_value(rate(j, q) * normalized_time)).exp()
                assert abs(decimal_value(Fraction(finite))-reference) <= Decimal(q)**(j-b)


def finite_scaled_survival(b, q, horizon):
    """Lower-triangular Markov power by squaring at high precision."""
    with localcontext() as context:
        context.prec = 65
        p = [[decimal_value(value) for value in transition(j, b, q).values()]
             for j in range(b+1)]
        distribution = [Decimal(0)]*b + [Decimal(1)]
        steps = int(horizon * q**b)
        while steps:
            if steps % 2:
                distribution = [sum(distribution[j]*p[j][k] for j in range(k,b+1))
                                for k in range(b+1)]
            steps //= 2
            if steps:
                p = [[sum(p[j][l]*p[l][k] for l in range(k,j+1)) for k in range(j+1)]
                     for j in range(b+1)]
        assert abs(sum(distribution) - 1) < Decimal('1e-40')
        return sum(distribution[1:])


def truncated_survival(q, k, horizon, last):
    """Survival of an exact finite sum of independent exponentials."""
    with localcontext() as context:
        context.prec = 65
        rates = [rate(i,q) for i in range(k+1,last+1)]
        terms = []
        for alpha in rates:
            coefficient = prod(beta/(beta-alpha) for beta in rates if beta != alpha)
            terms.append(decimal_value(coefficient) * (-horizon * decimal_value(alpha)).exp())
        return sum(terms)


def check_scaling():
    limit_at_one = truncated_survival(2, 0, Decimal(1), 42)
    limit_two_pairs = truncated_survival(2, 1, Decimal(1), 42)
    assert abs(limit_at_one - Decimal('0.508125940737')) < Decimal('1e-12')
    assert abs(limit_two_pairs - Decimal('0.073790945357')) < Decimal('1e-12')
    for q in (2, 3):
        # Bracket the infinite mean by geometric bounds on the omitted series.
        last = 42
        lower = sum(1/rate(j, q) for j in range(1,last+1)) + Fraction(1,q**last)
        upper = lower - Fraction(1,q**last)
        upper += Fraction(1,q**last) / (1-Fraction(1,q**(2*last+2)))
        assert upper-lower < Fraction(1,10**30)
        for b in (4, 8, 12):
            print('mean', q, b, f'{decimal_value(expected_scaled_lifetime(b,q)):.12f}')
        print('mean limit', q, f'{decimal_value(lower):.12f}')
        for u in (Decimal('0.5'), Decimal('1'), Decimal('2')):
            # A sum containing its first exponential has density bounded
            # by the rate of that exponential, by convolution.
            tail_mean = (Decimal(q)**-42)/(1-Decimal(q)**-86)
            low = truncated_survival(q, 0, u, 42)
            up = low + decimal_value(rate(1,q))*tail_mean
            assert up-low < Decimal('0.000000000001')
            values = [finite_scaled_survival(b,q,u) for b in (4,8,12)]
            assert abs(values[-1]-low) < Decimal('0.003')
            print('survival', q, str(u), *(f'{x:.10f}' for x in values),
                  f'limit near {low:.10f}')


if __name__ == '__main__':
    check_tableaus()
    check_outcome_tensors()
    check_rates_and_bounds()
    check_transform_and_comparison()
    check_explicit_error()
    check_scaling()
    print('PASS exact networks, transform, finite comparison, and survival benchmarks')
