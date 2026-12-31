# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact symplectic validation for measurement-assisted entanglement."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import prod


def rref(rows, width, q):
    rows = [list(row) for row in rows]
    pivots = []
    for col in range(width):
        level = len(pivots)
        index = next((i for i in range(level, len(rows)) if rows[i][col]), None)
        if index is None:
            continue
        rows[level], rows[index] = rows[index], rows[level]
        inv = pow(rows[level][col], -1, q)
        rows[level] = [(value * inv) % q for value in rows[level]]
        for i, row in enumerate(rows):
            if i != level and row[col]:
                factor = row[col]
                rows[i] = [(value - factor * base) % q
                           for value, base in zip(row, rows[level])]
        pivots.append(col)
        if len(pivots) == len(rows):
            break
    return rows[:len(pivots)], pivots


def nullspace(rows, width, q):
    echelon, pivots = rref(rows, width, q)
    answer = []
    for free in sorted(set(range(width)) - set(pivots)):
        vector = [0] * width
        vector[free] = 1
        for row, pivot in zip(echelon, pivots):
            vector[pivot] = -row[free] % q
        answer.append(vector)
    return answer


def subspaces(dimension, q):
    for k in range(dimension + 1):
        for pivots in combinations(range(dimension), k):
            free = sorted(set(range(dimension)) - set(pivots))
            cells = [(i, j) for i, pivot in enumerate(pivots)
                     for j in free if j > pivot]
            for coefficients in product(range(q), repeat=len(cells)):
                rows = [[0] * dimension for _ in pivots]
                for i, pivot in enumerate(pivots):
                    rows[i][pivot] = 1
                for (i, j), value in zip(cells, coefficients):
                    rows[i][j] = value
                yield rows, pivots


def lagrangians(n, q):
    """Enumerate X projections, each with all symmetric pairings."""
    for space, pivots in subspaces(n, q):
        vertical = [[0] * n + row for row in nullspace(space, n, q)]
        cells = list(combinations_with_replacement(range(len(pivots)), 2))
        for coefficients in product(range(q), repeat=len(cells)):
            lifts = [[0] * n for _ in pivots]
            for (i, j), value in zip(cells, coefficients):
                lifts[i][pivots[j]] = value
                lifts[j][pivots[i]] = value
            yield [x + z for x, z in zip(space, lifts)] + vertical


def canonical_rows(eab, a, b, g, local):
    # The order is A=(AB, AC, GHZ), B=(AB, BC, GHZ), C=(AC, BC, GHZ, local).
    n_a, n_b, n_c = eab + a + g, eab + b + g, a + b + g + local
    ab_size = n_a + n_b
    n = ab_size + n_c
    rows = []

    def generator(x_terms, z_terms):
        row = [0] * (2 * n)
        for i, value in x_terms:
            row[i] = value
        for i, value in z_terms:
            row[n + i] = value
        return row

    def pair(i, j):
        rows.append(generator(((i, 1), (j, 1)), ()))
        rows.append(generator((), ((i, 1), (j, -1))))

    for i in range(eab):
        pair(i, n_a + i)
    for i in range(a):
        pair(eab + i, ab_size + i)
    for i in range(b):
        pair(n_a + eab + i, ab_size + a + i)
    for i in range(g):
        j_a, j_b, j_c = eab + a + i, n_a + eab + b + i, ab_size + a + b + i
        rows.append(generator(((j_a, 1), (j_b, 1), (j_c, 1)), ()))
        rows.append(generator((), ((j_a, 1), (j_c, -1))))
        rows.append(generator((), ((j_b, 1), (j_c, -1))))
    for i in range(local):
        rows.append(generator((), ((ab_size + a + b + g + i, 1),)))
    assert len(rows) == n
    return rows, n_a, n_b, n_c


def pairing(left, right, n, q):
    return sum(left[j] * right[n+j] - left[n+j] * right[j]
               for j in range(n)) % q


def linear_combination(coeffs, rows, indices, q):
    return [sum(coeff * row[j] for coeff, row in zip(coeffs, rows)) % q
            for j in indices]


def post_group(initial, n_a, n_b, n_c, measurement, q):
    n = n_a + n_b + n_c
    n_ab = n_a + n_b
    local_c = [row[n_ab:n] + row[n+n_ab:] for row in initial]
    membership_tests = nullspace(measurement, 2*n_c, q)
    constraints = [[sum(a * b for a, b in zip(row, test)) % q for row in local_c]
                   for test in membership_tests]
    retained = nullspace(constraints, n, q)
    ab_columns = list(range(n_ab)) + list(range(n, n+n_ab))
    post, _ = rref([linear_combination(v, initial, ab_columns, q)
                    for v in retained], 2*n_ab, q)
    return post


def restricted_half_rank(rows, a, b, q):
    local_a = [row[:a] + row[a+b:2*a+b] for row in rows]
    form = [[pairing(left, right, a, q) for right in local_a] for left in local_a]
    rank = len(rref(form, len(local_a), q)[1])
    assert rank % 2 == 0
    return rank // 2


def measured_entanglement(initial, n_a, n_b, n_c, measurement, q):
    post = post_group(initial, n_a, n_b, n_c, measurement, q)
    assert len(post) == n_a + n_b
    return restricted_half_rank(post, n_a, n_b, q)


def gaussian(n, k, q):
    return int(Fraction(prod(q**(n-i)-1 for i in range(k)),
                        prod(q**(k-i)-1 for i in range(k))))


def lag_count(n, q):
    return prod(q**i+1 for i in range(1, n+1))


def iso(n, k, q):
    return int(Fraction(prod(q**(2*(n-i))-1 for i in range(k)),
                        prod(q**(k-i)-1 for i in range(k))))


def symplectic(n, q):
    return q**(n*n) * prod(q**(2*i)-1 for i in range(1, n+1))


def predicted(eab, a, b, g, q):
    weights = Counter()
    for h in range(g + 1):
        r = g - h
        h_mass = Fraction(gaussian(g, h, q) * lag_count(a+b, q)
                          * q**(r*(a+b)+r*(r+1)//2), lag_count(a+b+g, q))
        for j in range(min(a, b) + 1):
            j_mass = Fraction(iso(a, a-j, q)*iso(b, b-j, q)*symplectic(j, q),
                              lag_count(a+b, q))
            weights[eab+g-h+j] += h_mass * j_mass
    assert sum(weights.values()) == 1
    return weights


def check_type(eab, a, b, g, local, q):
    initial, n_a, n_b, n_c = canonical_rows(eab, a, b, g, local)
    observed = Counter(measured_entanglement(initial, n_a, n_b, n_c, m, q)
                       for m in lagrangians(n_c, q))
    total = lag_count(n_c, q)
    observed_mass = {value: Fraction(count, total) for value, count in observed.items()}
    assert observed_mass == predicted(eab, a, b, g, q)
    print(q, (eab, a, b, g, local),
          [(value, str(mass)) for value, mass in sorted(observed_mass.items())],
          flush=True)


def isotropic_groups(n, t, q):
    for basis, _ in subspaces(2*n, q):
        if len(basis) > t:
            return
        if len(basis) == t and not any(pairing(x, y, n, q)
                                      for x, y in combinations(basis, 2)):
            yield basis


def reduce_tail(w, n, g, q):
    active = n - g
    t = len(w)
    x_tail = [[row[j] for row in w] for j in range(active, n)]
    orth = nullspace(x_tail, t, q)
    paired_rank = t - len(orth)
    kept_cols = list(range(active)) + list(range(n, n+active))
    reduced, _ = rref([linear_combination(v, w, kept_cols, q)
                       for v in orth], 2*active, q)
    common_dim = len(orth) - len(reduced)
    return common_dim, paired_rank, reduced


def reduction_distribution(m, g, t, q):
    normalization = iso(m+g, t, q)
    out = {}
    for h in range(min(g, t) + 1):
        for r in range(min(g-h, t-h) + 1):
            k = t - h - r
            if k > m:
                continue
            exponent = (g-h)*k + r*(g-h+2*(m-k)) - r*(r-1)//2
            numerator = gaussian(g, h, q)*iso(m, k, q)*gaussian(g-h, r, q)*q**exponent
            out[h, r, k] = Fraction(numerator, normalization)
    assert sum(out.values()) == 1
    return out


def general_linear(n, q):
    return prod(q**n-q**i for i in range(n))


def rank_distribution(a, b, k, q):
    out = Counter()
    for alpha in range(min(a, k)+1):
        for beta in range(min(b, k-alpha)+1):
            remaining = k - alpha - beta
            for e in range(remaining//2+1):
                z = remaining - 2*e
                if min(a-alpha, b-beta) < z+e:
                    continue
                choose = iso(a, alpha, q)*iso(b, beta, q)
                choose *= iso(a-alpha, z, q)*iso(b-beta, z, q)
                numerator = symplectic(a-alpha-z, q)*symplectic(b-beta-z, q)
                numerator *= choose*general_linear(z,q)*q**(2*e*z)
                denominator = symplectic(e,q)*symplectic(a-alpha-z-e,q)
                denominator *= symplectic(b-beta-z-e,q)*iso(a+b,k,q)
                out[e] += Fraction(numerator, denominator)
    assert sum(out.values()) == 1
    return out


def partial_predicted(eab, a, b, g, local, t, q):
    out = Counter()
    for (_, _, t_eff), local_mass in reduction_distribution(a+b+g, local, t, q).items():
        for (_, r, k), ghz_mass in reduction_distribution(a+b, g, t_eff, q).items():
            for e, mass in rank_distribution(a, b, k, q).items():
                out[eab+r+e] += local_mass*ghz_mass*mass
    assert sum(out.values()) == 1
    return out


def check_partial(eab, a, b, g, local, t, q):
    initial, n_a, n_b, n_c = canonical_rows(eab, a, b, g, local)
    observed = Counter()
    local_classes = Counter()
    ghz_classes = Counter()
    ranks = Counter()
    for w in isotropic_groups(n_c, t, q):
        post = post_group(initial, n_a, n_b, n_c, w, q)
        direct = restricted_half_rank(post, n_a, n_b, q)
        h0, r0, w0 = reduce_tail(w, n_c, local, q)
        h, r, reduced = reduce_tail(w0, n_c-local, g, q)
        k = len(reduced)
        local_classes[h0, r0, len(w0)] += 1
        ghz_classes[(h0, r0, len(w0)), (h, r, k)] += 1
        e = restricted_half_rank(reduced, a, b, q)
        ranks[(h0, r0, len(w0)), (h, r, k), e] += 1
        assert direct == eab+r+e
        observed[direct] += 1
    total = iso(n_c, t, q)
    assert sum(observed.values()) == total
    mass = {value: Fraction(count, total) for value, count in observed.items()}
    assert mass == partial_predicted(eab, a, b, g, local, t, q)
    ghz_checks = min(g, t)
    optimal = eab + ghz_checks + min(a, b, (t-ghz_checks)//2)
    assert max(observed) == optimal
    local_prob = reduction_distribution(a+b+g, local, t, q)
    for key, value in local_classes.items():
        assert Fraction(value, total) == local_prob[key]
    for (key0, key), value in ghz_classes.items():
        assert Fraction(value, local_classes[key0]) == reduction_distribution(a+b, g, key0[-1], q)[key]
    for (key0, key, e), value in ranks.items():
        assert Fraction(value, ghz_classes[key0, key]) == rank_distribution(a, b, key[-1], q)[e]
    print(q, (eab, a, b, g, local, t),
          [(value, str(weight)) for value, weight in sorted(mass.items())],
          flush=True)


def check_bernoulli_law():
    for q, m, g in ((2, 0, 4), (2, 3, 4), (3, 0, 2), (5, 2, 3)):
        masses = [Fraction(1)]
        for i in range(1, g+1):
            p = Fraction(1, 1+q**(m+i))
            updated = [Fraction(0)] * (len(masses)+1)
            for k, mass in enumerate(masses):
                updated[k] += (1-p)*mass
                updated[k+1] += p*mass
            masses = updated
        count_law = reduction_distribution(m, g, m+g, q)
        assert {h: mass for (h, _, _), mass in count_law.items()} == dict(enumerate(masses))


def check_rectangular_alternating_approximation():
    for q, a, b, g, t in ((2, 2, 3, 2, 2), (2, 8, 8, 2, 2),
                          (3, 4, 4, 1, 3), (3, 3, 5, 3, 2)):
        rank_law = Counter()
        for r in range(min(t, g)+1):
            rectangular_count = gaussian(g, r, q)*prod(q**t-q**i for i in range(r))
            h = t-r
            cells = list(combinations(range(h), 2))
            matrix_count = q**len(cells)
            for entries in product(range(q), repeat=len(cells)):
                form = [[0] * h for _ in range(h)]
                for (i, j), value in zip(cells, entries):
                    form[i][j], form[j][i] = value, -value % q
                alternating_rank = len(rref(form, h, q)[1])
                rank_law[r+alternating_rank//2] += Fraction(rectangular_count,
                                                             matrix_count*q**(t*g))
        exact = partial_predicted(0, a, b, g, 0, t, q)
        assert sum(rank_law.values()) == 1
        distance = sum(abs(exact[k]-rank_law[k]) for k in exact.keys() | rank_law.keys())/2
        bound = sum(Fraction(1, q**(2*(n-t))) for n in (a+b, a, b))/(q*q-1)
        assert distance <= bound
        if (q, a, b, g, t) == (2, 8, 8, 2, 2):
            assert rank_law == {0: Fraction(1, 32), 1: Fraction(19, 32), 2: Fraction(12, 32)}
            assert bound < Fraction(163, 1_000_000)


if __name__ == "__main__":
    for case in ((0, 0, 0, 2, 0, 2), (0, 1, 1, 1, 0, 2),
                 (1, 1, 1, 1, 1, 2), (0, 0, 0, 2, 1, 3),
                 (0, 1, 1, 1, 0, 3), (0, 2, 1, 0, 0, 3)):
        check_type(*case)

    for case in ((0,0,0,2,0,1,2), (0,1,1,1,0,1,2), (0,1,1,1,0,2,2),
                 (1,1,1,1,1,2,2), (0,1,1,1,0,2,3), (0,0,0,2,1,1,3),
                 (0,1,1,0,0,0,2), (0,1,1,0,0,2,3)):
        check_partial(*case)
    check_bernoulli_law()
    check_rectangular_alternating_approximation()
    print("PASS exact helper yields, rank budgets, and random-matrix approximation")
