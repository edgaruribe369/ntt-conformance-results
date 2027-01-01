# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks of below-half negativity and Pfaffian valuation laws."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import prod
from random import Random


def valuation(value, prime, cap):
    for exponent in range(cap):
        if value % prime:
            return exponent
        value //= prime
    return cap


def image_log(matrix, prime, depth):
    """Compute the image order by ordinary row/column Smith elimination."""
    modulus = prime**depth
    matrix = [list(row) for row in matrix]
    size = len(matrix)
    exponent = 0
    for start in range(size):
        pivot_exponent, row, col = min(
            (valuation(matrix[row][col], prime, depth), row, col)
            for row in range(start, size)
            for col in range(start, size)
        )
        if pivot_exponent == depth:
            break
        matrix[start], matrix[row] = matrix[row], matrix[start]
        for entries in matrix:
            entries[start], entries[col] = entries[col], entries[start]
        scale = prime**pivot_exponent
        inverse = pow(matrix[start][start] // scale, -1, modulus // scale)
        for row in range(start + 1, size):
            coefficient = (matrix[row][start] // scale) * inverse
            for col in range(start + 1, size):
                matrix[row][col] = (matrix[row][col] - coefficient*matrix[start][col]) % modulus
            matrix[row][start] = 0
        # Once the pivot column is zero below its diagonal, clearing its
        # pivot row by column operations leaves the trailing matrix unchanged.
        exponent += depth - pivot_exponent
    return exponent


def alternating(size, coordinates):
    matrix = [[0]*size for _ in range(size)]
    for (i, j), value in zip(
        ((i, j) for i in range(size) for j in range(i + 1, size)), coordinates
    ):
        matrix[i][j], matrix[j][i] = value, -value
    return matrix


def weighted(matrix, lengths, prime, depth):
    return [
        [prime**(2*depth-u-v)*entry for entry, v in zip(row, lengths)]
        for row, u in zip(matrix, lengths)
    ]


def check_binary_histograms():
    expected = {
        1: (Fraction(1, 2), Fraction(1, 2)),
        2: (Fraction(1, 16), Fraction(7, 16), Fraction(1, 2)),
        3: tuple(Fraction(numerator, 512) for numerator in (1, 35, 252, 224)),
    }
    for gap, probabilities in expected.items():
        size = gap + 1
        lengths = (2,)*gap + (1,)
        counts = Counter()
        total = 4**(size*(size-1)//2)
        for coordinates in product(range(4), repeat=size*(size-1)//2):
            form = weighted(alternating(size, coordinates), lengths, 2, 2)
            exponent = image_log(form, 2, 2)
            assert exponent % 2 == 0
            assert exponent//2 < len(probabilities)
            counts[exponent//2] += 1
            if gap <= 2:
                # A literal image count validates the independent Smith count.
                outputs = {
                    tuple(sum(x*y for x, y in zip(row, vector)) % 4 for row in form)
                    for vector in product(range(4), repeat=size)
                }
                assert len(outputs) == 2**exponent
        assert tuple(Fraction(counts[i], total) for i in range(len(probabilities))) == probabilities
        print(f"PASS binary gap {gap}, one short factor, depth 2: {probabilities}")


@cache
def field_half_ranks(prime, size):
    total = prime**(size*(size-1)//2)
    counts = Counter()
    for coordinates in product(range(prime), repeat=size*(size-1)//2):
        counts[image_log(alternating(size, coordinates), prime, 1)//2] += 1
    return {half_rank: Fraction(count, total) for half_rank, count in counts.items()}


@cache
def clipped_loss(prime, size, depth):
    """Pfaffian loss from exact field-rank paths, clipping each valuation."""
    if depth == 0 or size < 2:
        return {0: Fraction(1)}
    law = defaultdict(Fraction)
    for pairs, probability in field_half_ranks(prime, size).items():
        remaining = size - 2*pairs
        for loss, mass in clipped_loss(prime, remaining, depth - 1).items():
            law[remaining//2 + loss] += probability*mass
    assert sum(law.values()) == 1
    return dict(law)


def geometric_sum_masses(prime, rates, degree):
    masses = [Fraction(1)] + [Fraction(0)]*degree
    for rate in rates:
        ratio = Fraction(1, prime**rate)
        masses = [
            sum(masses[k-h]*(1-ratio)*ratio**h for h in range(k + 1))
            for k in range(degree + 1)
        ]
    return masses


def check_loss_laws():
    cases = [(2, size) for size in range(1, 7)] + [(3, size) for size in range(1, 5)]
    for prime, size in cases:
        depth = 6
        pairs = size//2
        rates = tuple(2*j-1+2*(size % 2) for j in range(1, pairs + 1))
        predicted = geometric_sum_masses(prime, rates, depth - 1)
        direct = clipped_loss(prime, size, depth)
        # Any valuation at or above depth contributes a clipped loss at
        # least depth, so each lower loss is an exact untruncated mass.
        assert [direct.get(k, 0) for k in range(depth)] == predicted
    print(f"PASS {len(cases)} even/odd Pfaffian loss laws from exact field-rank paths")


def conjugate_in_place(matrix, destination, source, multiple):
    """Apply an integral basis shear by congruence."""
    for row in matrix:
        row[destination] += multiple*row[source]
    for column in range(len(matrix)):
        matrix[destination][column] += multiple*matrix[source][column]


def check_elimination():
    rng = Random(73014)
    count = 0
    for prime in (2, 3, 5):
        for gap in range(1, 6):
            for fixture in range(12):
                pair_valuations = [rng.randrange(3) for _ in range(gap//2)]
                short_lengths = [rng.randrange(1, 4) for _ in range(fixture % 4)]
                if fixture % 2:
                    depth = sum(pair_valuations)+sum(short_lengths)+1
                else:
                    depth = max(1, max(pair_valuations, default=0)+2*max(short_lengths, default=0))
                size = gap + len(short_lengths)
                form = [[0]*size for _ in range(size)]
                for i, exponent in enumerate(pair_valuations):
                    form[2*i][2*i+1] = prime**exponent
                    form[2*i+1][2*i] = -prime**exponent
                for i in range(size):
                    for j in range(max(i+1, gap), size):
                        form[i][j] = rng.randrange(prime**depth)
                        form[j][i] = -form[i][j]
                star = 0
                if gap % 2:
                    star = max(
                        (length - valuation(form[gap-1][gap+j], prime, length)
                         for j, length in enumerate(short_lengths)),
                        default=0,
                    )
                expected = (gap//2)*depth - sum(pair_valuations) + star
                for i in range(gap - 1):
                    conjugate_in_place(form, i, i+1, rng.randrange(7)-3)
                exponent = image_log(weighted(form, [depth]*gap+short_lengths, prime, depth),
                                     prime, depth)
                assert exponent == 2*expected
                count += 1
    print(f"PASS {count} exact weighted-block fixtures, including the depth threshold")


def check_binary_limits():
    # The odd gap-three centered law is a difference of independent
    # geometric variables with ratios 1/16 and 1/8.
    long_ratio, short_ratio = Fraction(1, 8), Fraction(1, 16)
    centered_zero = (1-long_ratio)*(1-short_ratio)/(1-long_ratio*short_ratio)
    assert centered_zero == Fraction(105, 127)
    assert centered_zero * (1/(1-short_ratio) + long_ratio/(1-long_ratio)) == 1
    assert (1-Fraction(1, 4)) == Fraction(3, 4)
    assert geometric_sum_masses(2, (1,), 4) == [Fraction(1, 2**(i+1)) for i in range(5)]
    print("PASS binary centered laws at gaps 1, 2 and 3")


def pairing_three(left, right):
    return sum(left[i]*right[i+3] - left[i+3]*right[i] for i in range(3))


def three_ququart_modules():
    """Generate each free Lagrangian from its normalized pivot minor."""
    positions = range(6)
    for pivots in combinations(positions, 3):
        free = tuple(i for i in positions if i not in pivots)
        field_positions = tuple((row, column) for row, pivot in enumerate(pivots)
                                for column in free if column > pivot)
        ring_positions = tuple(product(range(3), free))
        for bits in product((0, 1), repeat=len(field_positions)):
            residue = [[int(column == pivot) for column in positions] for pivot in pivots]
            for (row, column), bit in zip(field_positions, bits):
                residue[row][column] = bit
            if any(pairing_three(x, y) % 2 for x, y in combinations(residue, 2)):
                continue
            for lift in product((0, 2), repeat=len(ring_positions)):
                basis = [row.copy() for row in residue]
                for (row, column), bit in zip(ring_positions, lift):
                    basis[row][column] += bit
                if any(pairing_three(x, y) % 4 for x, y in combinations(basis, 2)):
                    continue
                columns = tuple(zip(*basis))
                yield [tuple(sum(x*y for x, y in zip(v, column)) % 4 for column in columns)
                       for v in product(range(4), repeat=3)]


def power_of_two_log(number):
    exponent = number.bit_length() - 1
    assert number == 2**exponent
    return exponent


def check_three_ququart_erasure():
    counts = Counter()
    for labels in three_ququart_modules():
        surviving = [(x_a, z_a, x_b, z_b) for x_a, x_b, x_c, z_a, z_b, z_c in labels
                     if x_c == z_c == 0]
        doubled = {tuple(2*x % 4 for x in v) for v in surviving}
        length_two = power_of_two_log(len(doubled))
        length_one = power_of_two_log(len(surviving)) - 2*length_two
        local_directions = {(x_a, z_a) for x_a, z_a, _, _ in surviving}
        radical_size = sum(
            all((x_a*w_z - z_a*w_x) % 4 == 0 for w_x, w_z in local_directions)
            for x_a, z_a, _, _ in surviving
        )
        exponent = power_of_two_log(len(surviving)) - power_of_two_log(radical_size)
        assert exponent % 2 == 0
        lengths = (2,)*length_two + (1,)*length_one
        counts[lengths, exponent//2] += 1
    assert counts == {
        ((2,), 0): 5760,
        ((2, 1), 0): 1296, ((2, 1), 1): 864,
        ((2, 2), 0): 216, ((2, 2), 1): 216, ((2, 2), 2): 288,
    }
    total = sum(counts.values())
    law = tuple(Fraction(sum(mass for (_, e), mass in counts.items() if e == k), total)
                for k in range(3))
    assert total == 8640 and law == (Fraction(101, 120), Fraction(1, 8), Fraction(1, 30))
    print(f"PASS all {total} three-ququart inputs, erasing one site: {law}")


def check_one_sided_gap_two():
    for prime, depth in ((2, 3), (3, 2), (5, 1)):
        modulus = prime**depth
        measured = Counter(valuation(x*z-y*w, prime, depth)
                           for x, y, w, z in product(range(modulus), repeat=4))
        expected = geometric_sum_masses(prime, (1, 2), depth - 1)
        assert [Fraction(measured[i], modulus**4) for i in range(depth)] == expected
    print("PASS one-sided gap-two pairing loss G_1+G_2, binary no-deficit probability 3/8")


def check_one_sided_larger():
    # Two local modes and two unweighted vectors give a sole scalar
    # pairing, whose loss has rates 1 and 4 in the fixed-receiver law.
    prime, depth, modulus = 2, 2, 4
    counts = Counter()
    for x0, x1, z0, z1, y0, y1, w0, w1 in product(range(modulus), repeat=8):
        value = x0*w0+x1*w1-z0*y0-z1*y1
        counts[valuation(value, prime, depth)] += 1
    expected = geometric_sum_masses(prime, (1, 4), depth - 1)
    assert [Fraction(counts[i], modulus**8) for i in range(depth)] == expected

    # For one local mode and surplus at least two, the scalar minors of
    # the local two-row frame are all alternating Gram entries. The
    # first nontrivial Smith valuation is their minimum.
    for gap in (3, 4):
        counts.clear()
        pairs = tuple(combinations(range(gap), 2))
        for v in product(range(modulus), repeat=2*gap):
            loss = min(valuation(v[i]*v[j+gap]-v[j]*v[i+gap], prime, depth)
                       for i, j in pairs)
            counts[loss] += 1
        expected = geometric_sum_masses(prime, (gap-1, gap), depth - 1)
        assert [Fraction(counts[i], modulus**(2*gap)) for i in range(depth)] == expected
    print("PASS fixed-receiver even and saturation laws beyond the gap-two example")


@cache
def phi(count):
    return prod(1-Fraction(1, 2**j) for j in range(1, count+1))


def binary_window_expectation(gap, depth, payoff):
    """Exact probability enclosure by truncating the limiting Smith paths."""
    max_rank, terms = 6, 48
    q = Fraction(1, 2)

    def descend(path, probability):
        if path[-1] == 0 or len(path) == depth:
            lengths = tuple(sum(i < column for column in path) for i in range(path[0]))
            return probability*payoff(lengths)
        width = path[-1]
        return sum(descend(path+(r,), probability*q**(r*(r+gap)) *
                           phi(width)*phi(width+gap) /
                           (phi(width-r)*phi(r)*phi(r+gap)))
                   for r in range(width+1))

    estimate = sum(descend((r,), q**(r*(r+gap))*phi(terms)/(phi(r)*phi(r+gap)))
                   for r in range(max_rank+1))
    # The finite product overestimates phi(infinity); its relative
    # missing factor lies between 1-sum_{j>terms}q^j and 1.
    product_tail = q**(terms+1)/(1-q)
    phi_lower = phi(2)*(1-q**3/(1-q))
    rank_tail = q**((max_rank+1)*(max_rank+1+gap))/(
        phi_lower**2*(1-q**(2*max_rank+3+gap))
    )
    return estimate*(1-product_tail), estimate+rank_tail


def check_rare_ppt_and_one_sided_mark():
    q = Fraction(1, 2)
    predicted = Fraction(105, 128)
    assert (1-q**3)*(1-q**4) == predicted
    for depth in (2, 4, 6):
        def scaled_ppt(lengths):
            total = 2*sum(lengths)
            total += sum(max(0, x+y-depth) for x, y in combinations(lengths, 2))
            return q**total

        lower, upper = binary_window_expectation(2, depth, scaled_ppt)
        # Both the short-pair effect and the clipping effect are supported
        # above log-size depth. For excess u, the size tail is bounded by
        # q^((u+1)(depth+1))/phi(u+1), by isolating its slowest geometric.
        clipping_error = q**(2*depth+3*(depth+1))/phi(3)
        pairing_error = predicted*q**(5*(depth+1))/phi(5)
        assert lower-pairing_error-clipping_error <= predicted
        assert predicted <= upper+pairing_error+clipping_error
        print(f"Binary gap-two scaled PPT depth {depth}: "
              f"[{float(lower):.12f}, {float(upper):.12f}], limit 105/128")

    depth = 8

    def one_sided_positive(lengths):
        return sum((1-q*q)*q**(2*g) *
                   (1-q**sum(max(0, length-g) for length in lengths))
                   for g in range(depth))

    lower, upper = binary_window_expectation(1, depth, one_sided_positive)
    # Clipping lengths is monotone and changes nothing when every
    # untruncated length is at most depth.
    upper += q**(2*(depth+1))/phi(2)
    assert lower <= Fraction(1, 5) <= upper
    assert upper-lower < Fraction(1, 90000)
    print(f"PASS one-sided binary gap-one positive probability 1/5 enclosed by "
          f"[{float(lower):.12f}, {float(upper):.12f}]")


if __name__ == "__main__":
    check_binary_histograms()
    check_loss_laws()
    check_elimination()
    check_binary_limits()
    check_three_ququart_erasure()
    check_one_sided_gap_two()
    check_one_sided_larger()
    check_rare_ppt_and_one_sided_mark()
