# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact Weyl partial transposes and primitive-frame counts for cyclic qudits."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt, prod


def pairing(left, right, sites, modulus):
    return sum(left[i]*right[sites + i] - left[sites + i]*right[i]
               for i in range(sites)) % modulus


class CyclotomicRing:
    """Integer coefficients modulo the prime-power cyclotomic polynomial."""

    def __init__(self, prime, order):
        self.order = order
        step = order // prime
        self.degree = order - step
        self.zero = (0,) * self.degree
        self.one = (1,) + (0,) * (self.degree - 1)
        self.powers = []
        for exponent in range(order):
            coeff = [0] * self.degree
            if exponent < self.degree:
                coeff[exponent] = 1
            else:
                for j in range(prime - 1):
                    coeff[(exponent % step) + j*step] = -1
            self.powers.append(tuple(coeff))
        self.power_terms = [
            tuple((i, value) for i, value in enumerate(coeff) if value)
            for coeff in self.powers
        ]

    def multiply(self, left, right):
        result = [0] * self.degree
        for i, x in enumerate(left):
            if not x:
                continue
            for j, y in enumerate(right):
                if not y:
                    continue
                for exponent, sign in self.power_terms[(i + j) % self.order]:
                    result[exponent] += x*y*sign
        return tuple(result)

    def conjugate(self, coeff):
        result = [0] * self.degree
        for k, value in enumerate(coeff):
            for exponent, sign in self.power_terms[-k % self.order]:
                result[exponent] += value*sign
        return tuple(result)

    def accumulate(self, matrix, coordinate, coeff):
        entry = matrix.setdefault(coordinate, [0] * self.degree)
        for i, value in enumerate(coeff):
            entry[i] += value

    def freeze(self, matrix):
        return {coordinate: tuple(coeff) for coordinate, coeff in matrix.items()
                if any(coeff)}

    def matrix_product(self, left, right):
        rows = defaultdict(list)
        for (row, col), coeff in right.items():
            rows[row].append((col, coeff))
        result = {}
        for (row, middle), x in left.items():
            for col, y in rows[middle]:
                self.accumulate(result, (row, col), self.multiply(x, y))
        return self.freeze(result)

    def matrix_trace(self, matrix):
        coeff = [0] * self.degree
        for (row, col), entry in matrix.items():
            if row == col:
                for i, value in enumerate(entry):
                    coeff[i] += value
        assert not any(coeff[1:])
        return coeff[0]


def weyl_product(left, right, dimension, ring_order):
    label_l, phase_l = left
    label_r, phase_r = right
    label = tuple((x + y) % dimension for x, y in zip(label_l, label_r))
    shift = sum(label_l[2 + i] * label_r[i] for i in range(2))
    return label, (phase_l + phase_r + (ring_order // dimension) * shift) % ring_order


def label_order(label, dimension):
    """Return the additive order of a Weyl label."""
    for order in range(1, dimension + 1):
        if all(order*x % dimension == 0 for x in label):
            return order
    raise AssertionError("a finite ring label must have finite order")


def group_elements(generators, dimension, ring_order):
    """Build a phased abelian stabilizer and verify closure and label uniqueness."""
    identity = ((0, 0, 0, 0), 0)
    elements = {identity}
    for i, label in enumerate(generators):
        order = label_order(label, dimension)
        raw = (label, 0)
        power = identity
        for _ in range(order):
            power = weyl_product(power, raw, dimension, ring_order)
        phase = next(phase for phase in range(ring_order)
                     if (phase*order + power[1]) % ring_order == 0)
        phase = (phase + (i + 1)*(ring_order // order)) % ring_order
        generator = label, phase
        powers = [identity]
        for _ in range(1, order):
            powers.append(weyl_product(powers[-1], generator, dimension, ring_order))
        assert weyl_product(powers[-1], generator, dimension, ring_order) == identity
        for element in elements:
            assert weyl_product(element, generator, dimension, ring_order) == weyl_product(
                generator, element, dimension, ring_order
            )
        elements = {weyl_product(e, g, dimension, ring_order) for e in elements for g in powers}
    assert len({label for label, _ in elements}) == len(elements)
    return elements


def matrix_partial_transpose(elements, dimension, ring):
    """Construct the exact unnormalized density operator and transpose party A."""
    normal = {}
    for (shift_a, shift_b, clock_a, clock_b), phase in elements:
        for a, b in product(range(dimension), repeat=2):
            row = ((a + shift_a) % dimension) * dimension + (b + shift_b) % dimension
            col = a*dimension + b
            exponent = ((ring.order // dimension) * (clock_a*a + clock_b*b) + phase) % ring.order
            ring.accumulate(normal, (row, col), ring.powers[exponent])
    result = {}
    for (row, col), coeff in ring.freeze(normal).items():
        row_a, row_b = divmod(row, dimension)
        col_a, col_b = divmod(col, dimension)
        result[col_a*dimension + row_b, row_a*dimension + col_b] = coeff
    return result


def spectrum_exact(matrix, dimension, ring):
    """Infer the physical spectrum from an exact matrix annihilating polynomial."""
    for (row, col), coeff in matrix.items():
        assert matrix[col, row] == ring.conjugate(coeff)
    assert ring.matrix_trace(matrix) == dimension**2
    square = ring.matrix_product(matrix, matrix)
    fourth = ring.matrix_product(square, square)
    trace_square = ring.matrix_trace(square)
    scale, remainder = divmod(ring.matrix_trace(fourth), trace_square)
    assert remainder == 0 and scale > 0
    assert fourth == {coordinate: tuple(scale*value for value in coeff)
                      for coordinate, coeff in square.items()}
    # Hermiticity and X^4=scale*X^2 give spectrum in {0,±sqrt(scale)}.
    root = isqrt(scale)
    assert root*root == scale
    nonzero = trace_square // scale
    signed_count = ring.matrix_trace(matrix) // root
    positive = (nonzero + signed_count) // 2
    negative = (nonzero - signed_count) // 2
    return Fraction(root, dimension**2), positive, negative


def direct_index(elements, dimension):
    labels = [label for label, _ in elements]
    radical = [u for u in labels if all((u[0]*v[2] - u[2]*v[0]) % dimension == 0
                                        for v in labels)]
    return len(labels) // len(radical)


def check_physical_spectra():
    fixtures = (
        (2, 2, ((1, 1, 0, 0), (0, 0, 1, 3)), 4),
        (2, 2, ((1, 1, 1, 0), (0, 0, 1, 3)), 4),
        (2, 2, ((1, 1, 0, 0), (0, 0, 2, 2)), 2),
        (2, 2, ((2, 2, 0, 0), (0, 0, 2, 2)), 1),
        (2, 2, ((2, 0, 0, 0), (0, 0, 2, 0), (0, 0, 0, 1)), 1),
        (2, 3, ((2, 2, 0, 0), (0, 0, 2, 6)), 2),
        (2, 3, ((1, 1, 0, 0), (0, 0, 2, 6)), 4),
        (3, 2, ((1, 1, 1, 0), (0, 0, 3, 6)), 3),
        (3, 2, ((3, 3, 0, 0), (0, 0, 3, 6)), 1),
    )
    for prime, depth, generators, expected in fixtures:
        dimension = prime**depth
        ring = CyclotomicRing(prime, 2*dimension if prime == 2 else dimension)
        elements = group_elements(generators, dimension, ring.order)
        matrix = matrix_partial_transpose(elements, dimension, ring)
        magnitude, positive, negative = spectrum_exact(matrix, dimension, ring)
        norm = magnitude * (positive + negative)
        if prime == 2 and depth == 2 and generators == ((1, 1, 0, 0), (0, 0, 2, 2)):
            assert (magnitude, positive, negative) == (Fraction(1, 4), 6, 2)
        assert norm == expected
        assert norm**2 == direct_index(elements, dimension)
    print(f"PASS {len(fixtures)} exact physical partial-transpose spectra, including even Weyl phases")


def local_pair_counts(prime, sites):
    vectors = tuple(product(range(prime), repeat=2*sites))
    result = Counter()
    for u in vectors[1:]:
        span = {tuple(c*x % prime for x in u) for c in range(prime)}
        for v in vectors:
            if v not in span:
                result[pairing(u, v, sites, prime)] += 1
    return result


def local_pair_count_formula(prime, sites, value):
    span_solutions = prime if value == 0 else 0
    return (prime**(2*sites) - 1) * (prime**(2*sites - 1) - span_solutions)


def local_coordinates(vector, a, b):
    width = a + b
    return vector[:a] + vector[width:width + a], vector[a:width] + vector[width + a:]


def independent_pair(left, right, prime):
    left = tuple(x % prime for x in left)
    right = tuple(x % prime for x in right)
    return any(left) and right not in {
        tuple(c*x % prime for x in left) for c in range(prime)
    }


def check_primitive_two_frames(prime, depth, a, b):
    width = a + b
    dimension = prime**depth
    vectors = tuple(product(range(dimension), repeat=2*width))
    primitive = [v for v in vectors if any(x % prime for x in v)]
    gram_total = Counter()
    gram_good = Counter()
    for u in primitive:
        ua, ub = local_coordinates(u, a, b)
        for v in primitive:
            if not independent_pair(u, v, prime) or pairing(u, v, width, dimension):
                continue
            va, vb = local_coordinates(v, a, b)
            value = pairing(ua, va, a, dimension)
            gram_total[value] += 1
            if independent_pair(ua, va, prime) and independent_pair(ub, vb, prime):
                gram_good[value] += 1
    total = sum(gram_total.values())
    assert total == (prime**(2*width) - 1) * (prime**(2*width - 1) - prime) * prime**(
        (depth - 1)*(4*width - 1)
    )
    for value in range(dimension):
        good_expected = (
            local_pair_count_formula(prime, a, value % prime)
            * local_pair_count_formula(prime, b, -value % prime)
            * prime**((depth - 1)*(4*width - 2))
        )
        assert gram_good[value] == good_expected
    bad_upper = Fraction(
        (prime + 1)*(prime**(2*a) + prime**(2*b) - 2),
        prime**(2*width) - 1,
    )
    assert Fraction(total - sum(gram_good.values()), total) <= bad_upper
    print(f"p={prime}, s={depth}, A={a}, B={b}: {total} primitive isotropic frames")
    print("  local-Gram counts:", sorted(gram_total.items()))
    return gram_total


def nonnegative_exponent(prime, depth, value):
    """Compute the capped valuation by testing divisibility."""
    return next(e for e in range(depth + 1) if e == depth or value % prime**(e + 1))


def weighted_exponents(prime, depth, lengths, gram_counts):
    a, b = lengths
    result = Counter()
    for value, count in gram_counts.items():
        weight = prime**(2*depth - a - b)*value
        neg = depth - nonnegative_exponent(prime, depth, weight)
        result[neg] += count
    return result


if __name__ == "__main__":
    check_physical_spectra()
    for p, sites in ((2, 1), (2, 2), (3, 1), (3, 2)):
        observed = local_pair_counts(p, sites)
        assert all(observed[t] == local_pair_count_formula(p, sites, t)
                   for t in range(p))
    ququart_gram = check_primitive_two_frames(2, 2, 1, 1)
    check_primitive_two_frames(2, 1, 2, 2)
    check_primitive_two_frames(3, 1, 1, 1)
    finite_encoded = weighted_exponents(2, 2, (2, 1), ququart_gram)
    assert finite_encoded == {0: 6912, 1: 4608}
    assert Fraction(finite_encoded[1], sum(finite_encoded.values())) == Fraction(2, 5)
    assert weighted_exponents(2, 2, (1, 1), ququart_gram) == {0: sum(ququart_gram.values())}
    uniform_ring = Counter({value: 1 for value in range(4)})
    assert weighted_exponents(2, 2, (2, 1), uniform_ring) == {0: 2, 1: 2}
    assert weighted_exponents(2, 2, (2, 2), uniform_ring) == {0: 1, 1: 1, 2: 2}
    print("PASS finite and limiting weighted alternating laws for two surviving generators")
