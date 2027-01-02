# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact moment and partial-transpose tests using only the standard library."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, prod
from sys import argv


def compositions(total, slots):
    if slots == 1:
        yield (total,)
        return
    for head in range(total + 1):
        for tail in compositions(total - head, slots - 1):
            yield (head, *tail)


def multiplicity(histogram):
    return factorial(sum(histogram)) // prod(factorial(x) for x in histogram)


def positive(matrix, strict=False):
    """Rational symmetric Schur elimination, including zero pivots."""
    matrix = [list(row) for row in matrix]
    for i in range(len(matrix)):
        assert all(matrix[i][j] == matrix[j][i] for j in range(i))
    for pivot in range(len(matrix)):
        value = matrix[pivot][pivot]
        if value < 0 or (strict and value == 0):
            return False
        if value == 0:
            if any(matrix[j][pivot] != 0 for j in range(pivot + 1, len(matrix))):
                return False
            continue
        for i in range(pivot + 1, len(matrix)):
            if matrix[i][pivot] == 0:
                continue
            factor = matrix[i][pivot] / value
            for j in range(i, len(matrix)):
                matrix[j][i] -= factor * matrix[j][pivot]
    return True


def gram(moments, order):
    monomials = [powers for degree in range(order + 1)
                 for powers in compositions(degree, 2)]
    return [[moments[a + c, b + d] for c, d in monomials]
            for a, b in monomials]


def moment_functional(order, center=2):
    high = 64 * center**4
    middle = 4 * center**2
    base = {
        (0, 0): high, (1, 0): 1, (0, 1): middle,
        (2, 0): middle, (1, 1): center, (0, 2): 1,
        (3, 0): high, (2, 1): 1, (1, 2): middle, (0, 3): high,
    }
    moments = {
        (a, b): Fraction(base[a//2, b//2] if a % 2 == b % 2 == 0 else 0)
        for degree in range(7) for a, b in compositions(degree, 2)
    }
    assert positive(gram(moments, 3), strict=True)
    scales = []
    for degree in range(4, order + 1):
        moments.update({p: Fraction(0) for p in compositions(2*degree-1, 2)})
        homogeneous = {p: Fraction(sum(t**p[1] for t in range(1, degree+2)))
                       if p[0] % 2 == p[1] % 2 == 0 else Fraction(0)
                       for p in compositions(2*degree, 2)}
        scale = 1
        while True:
            moments.update({powers: scale*value for powers, value in homogeneous.items()})
            if positive(gram(moments, degree), strict=True):
                scales.append(scale)
                break
            scale *= 2
    return moments, scales


def raw_moment(moments, charge):
    return moments[2*(charge[1]+1), 2*(charge[2]+1)]


def first_receiver_polynomial(k, moments, alice, bob):
    coefficients = [Fraction(0) for _ in range(k)]
    for residual in compositions(k-1, 3):
        charge = tuple(residual[i] + (i == bob) - (i == alice) for i in range(3))
        coefficients[residual[1] + residual[2]] += (
            multiplicity(residual) * raw_moment(moments, charge)
        )
    return coefficients


def evaluate(coefficients, value):
    result = Fraction(0)
    for coeff in reversed(coefficients):
        result = result * value + coeff
    return result


def original_element(moments, tilt, left, right):
    a, x, y = left
    b, s, t = right
    n = tuple(x[i] + y[i] - (i == a) for i in range(3))
    m = tuple(s[i] + t[i] - (i == b) for i in range(3))
    if m != n:
        return Fraction(0)
    return raw_moment(moments, n) * prod(tilt[i]**n[i] for i in range(3))


def exact_partial_transposes(k, moments, tilt):
    """Build transposed blocks directly by swapping the transposed histograms."""
    checked = 0
    for cut in range(k + 1):
        sectors = defaultdict(list)
        for i, h, g in product(range(3), compositions(cut, 3), compositions(k-cut, 3)):
            charge = tuple((j == i) + h[j] - g[j] for j in range(3))
            sectors[charge].append((i, h, g))
        for vectors in sectors.values():
            matrix = [[original_element(moments, tilt, (i, H, g), (I, h, G))
                       for I, H, G in vectors] for i, h, g in vectors]
            assert positive(matrix), (k, cut, vectors)
            checked += 1
    return checked


def direct_full_matrix(k, moments, tilt, matched_mass, expected):
    """For k=3 reconstruct ordered-basis matrices, not histogram entries."""
    words = tuple(product(range(3), repeat=k+1))
    index = {word: i for i, word in enumerate(words)}
    states = [(word[0], (0, 0, 0), tuple(word[1:].count(i) for i in range(3)))
              for word in words]
    matrix = [[original_element(moments, tilt, a, b) for b in states] for a in states]
    for x, a in enumerate(words):
        swapped = (a[0], a[2], a[1], *a[3:])
        assert matrix[x] == matrix[index[swapped]]
    short = tuple(product(range(3), repeat=2))
    marginal = [[sum(matrix[index[(*a, *r)]][index[(*b, *r)]]
                     for r in product(range(3), repeat=k-1))
                 for b in short] for a in short]
    for i, a in enumerate(short):
        for j, b in enumerate(short):
            value = (matched_mass if a[0] == a[1] and b[0] == b[1]
                     else expected[a[0], a[1]] if i == j else 0)
            assert marginal[i][j] == value, (a, b, marginal[i][j], value)
    for cut in range(k + 1):
        transposed = [[matrix[index[(a[0], *b[1:cut+1], *a[cut+1:])]]
                             [index[(b[0], *a[1:cut+1], *b[cut+1:])]]
                       for b in words] for a in words]
        assert positive(transposed), cut


def check(k, chosen_tilt=None, center=2):
    moments, scales = moment_functional(k+2, center)
    cycle = tuple((i, (i+1) % 3) for i in range(3))
    coeff = {(i, j): first_receiver_polynomial(k, moments, i, j)
             for i, j in product(range(3), repeat=2)}
    assert coeff[0, 0] == coeff[1, 1] == coeff[2, 2]
    assert coeff[0, 0][0] == center
    assert all(coeff[edge][0] == 1 for edge in cycle)
    bound = max(sum(coeff[edge][1:]) for edge in cycle)
    eps = Fraction(chosen_tilt) if chosen_tilt is not None else 1 / (2*(1+bound))
    if k == 3 and center == 2 and eps == Fraction(1, 10**10):
        assert scales == [2**17, 2**41]
        assert coeff[0, 0] == [2, 34, 2952790016]
        assert coeff[0, 1] == [1, 271056896, 157916258027700224]
        assert coeff[1, 2] == [1, 2080, 66189787136]
        assert coeff[2, 0] == [1, 36, 1042]
    tilt = (Fraction(1), eps, eps)
    m = evaluate(coeff[0, 0], eps)
    expected = {(i, j): evaluate(poly, eps) * tilt[j]/tilt[i]
                for (i, j), poly in coeff.items()}
    ratio = prod(expected[edge] for edge in cycle) / m**3
    assert all(evaluate(coeff[edge], eps) <= Fraction(3, 2) for edge in cycle)
    assert ratio <= Fraction(3, 2*center)**3 < 1
    blocks = exact_partial_transposes(k, moments, tilt)
    if k == 3:
        direct_full_matrix(k, moments, tilt, m, expected)
    print(f"k={k}, Gram scales={scales}, epsilon={eps}, "
          f"cycle={float(ratio):.10f}, exact PT blocks={blocks}")
    if k == 3:
        for i, j in cycle:
            print(f"forward {i}{j}: {coeff[i, j]}")
        print(f"matched: {coeff[0, 0]}")


def parity_coverage():
    """Check that every admissible parity class shares a transpose charge."""
    for k in range(2, 13):
        for parity in product(range(2), repeat=3):
            target = {u for u in compositions(k+2, 3) if sum(i > 0 for i in u) >= 2
                      and tuple(i % 2 for i in u) == parity}
            if not target:
                continue
            cut = (k+2-sum(parity)) // 2
            charge = tuple(1-i for i in parity)
            found = set()
            for a, h, g in product(range(3), compositions(cut, 3), compositions(k-cut, 3)):
                if tuple((i == a)+h[i]-g[i] for i in range(3)) == charge:
                    found.add(tuple(h[i]+g[i]+1-(i == a) for i in range(3)))
            assert found == target, (k, parity, found, target)
    print("Verified complete parity-class coverage at k=2 through k=12.")


if __name__ == "__main__":
    for receivers in (map(int, argv[1:]) if len(argv) > 1 else (2, 3, 4)):
        check(receivers)
    if len(argv) == 1:
        check(3, Fraction(1, 2**30))
        check(3, Fraction(1, 10**10))
        check(3, center=8)
        parity_coverage()
