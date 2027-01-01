# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact finite-ring checks for fixed-receiver negativity."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from random import Random


def pairing(left, right):
    return sum(left[i] * right[i + 1] - left[i + 1] * right[i]
               for i in range(0, len(left), 2))


def valuation(value, prime, cap):
    for exponent in range(cap):
        if value % prime:
            return exponent
        value //= prime
    return cap


def content(vector, prime, cap):
    return min(valuation(entry, prime, cap) for entry in vector)


def cofactor(columns):
    first, second, third = columns
    return (pairing(second, third), -pairing(first, third), pairing(first, second))


def linear_combination(columns, coefficients):
    return tuple(sum(weight * entry for weight, entry in zip(coefficients, row))
                 for row in zip(*columns))


def geometric_mass(q, rate, exponent):
    ratio = q**rate
    return (1 - ratio) * ratio**exponent


def joint_projection_counts(prime, depth, ambient):
    """Exhaust the last two columns, stratifying first columns by content."""
    modulus = prime**depth
    vectors = tuple(product(range(modulus), repeat=ambient))
    counts = Counter()
    for g in range(depth + 1):
        first = (prime**g % modulus,) + (0,) * (ambient - 1)
        multiplicity = 1
        if g < depth:
            multiplicity = prime**((depth - g) * ambient)
            multiplicity -= prime**((depth - g - 1) * ambient)
        for second, third in product(vectors, repeat=2):
            columns = (first, second, third)
            cofactors = cofactor(columns)
            loss = content(cofactors, prime, depth)
            if loss == depth:
                counts[loss, 0] += multiplicity
                continue
            primitive = tuple(entry // prime**loss for entry in cofactors)
            local_radical = linear_combination(columns, primitive)
            radical_content = content(local_radical, prime, depth - loss)
            counts[loss, radical_content] += multiplicity
    return counts


def check_joint_projection():
    total_cases = 0
    for prime, depth, ambient in ((2, 2, 4), (3, 1, 4), (2, 1, 6)):
        counts = joint_projection_counts(prime, depth, ambient)
        total = prime**(3 * depth * ambient)
        observed = {pair: Fraction(count, total) for pair, count in counts.items()}
        q = Fraction(1, prime)
        expected = Counter()
        for loss in range(depth):
            loss_mass = sum(geometric_mass(q, 3, i) *
                            geometric_mass(q, ambient, loss - i)
                            for i in range(loss + 1))
            for t in range(depth - loss + 1):
                if t == depth - loss:
                    t_mass = q**((ambient - 2) * t)
                else:
                    t_mass = geometric_mass(q, ambient - 2, t)
                expected[loss, t] = loss_mass * t_mass
        expected[depth, 0] = 1 - sum(expected.values())
        assert observed == expected, (prime, depth, ambient, observed, expected)
        total_cases += len(observed)
        print(f"PASS p={prime}, depth={depth}, ambient={ambient}, {total:,} projected matrices")
        if (prime, depth, ambient) == (2, 2, 4):
            lower = sum(mass * q**(4 * (loss + t + 1))
                        for (loss, t), mass in observed.items() if loss + t < depth)
            upper = lower + sum(mass for (loss, t), mass in observed.items()
                                if loss + t == depth) * q**(4 * (depth + 1))
            expected_overshoot = Fraction(256, 6477)
            assert lower <= expected_overshoot <= upper
            print(f"Binary overshoot in [{float(lower):.9f}, {float(upper):.9f}], "
                  f"closed value {expected_overshoot}")
    assert total_cases == 12


def image_log(matrix, prime, depth):
    """Ordinary row and column Smith elimination modulo a prime power."""
    modulus = prime**depth
    data = [[value % modulus for value in row] for row in matrix]
    image_exponent = 0
    while data:
        val, i, j = min((valuation(value, prime, depth), i, j)
                        for i, row in enumerate(data) for j, value in enumerate(row))
        if val == depth:
            break
        data[0], data[i] = data[i], data[0]
        for row in data:
            row[0], row[j] = row[j], row[0]
        scale = prime**val
        unit_inverse = pow(data[0][0] // scale, -1, modulus)
        data = [[(row[k] - (row[0] // scale) * unit_inverse * data[0][k]) % modulus
                 for k in range(1, len(row))] for row in data[1:]]
        image_exponent += depth - val
    return image_exponent


def check_weighted_fixtures():
    rng = Random(92467)
    observed_positive_loss = observed_positive_content = 0
    for prime in (2, 3, 5):
        for fixture in range(100):
            depth = 8
            modulus = prime**depth
            columns = [tuple(rng.randrange(modulus) for _ in range(4)) for _ in range(5)]
            if fixture % 4 == 0:
                columns[0] = tuple(prime * value for value in columns[0])
            free = columns[:3]
            cofactors = cofactor(free)
            loss = content(cofactors, prime, depth)
            lengths = (1 + fixture % 2, 1 + fixture % 3)
            if loss + sum(lengths) >= depth:
                continue
            primitive = tuple(entry // prime**loss for entry in cofactors)
            radical = linear_combination(free, primitive)
            t = content(radical, prime, depth)
            observed_positive_loss += loss > 0
            observed_positive_content += t > 0
            extra = max(0, *(length - valuation(pairing(radical, column), prime, depth)
                             for length, column in zip(lengths, columns[3:])))
            scaled = free + [tuple(value * prime**(depth - length) for value in column)
                             for column, length in zip(columns[3:], lengths)]
            matrix = [[pairing(left, right) for right in scaled] for left in scaled]
            assert image_log(matrix, prime, depth) == 2 * (depth - loss + extra)
    assert observed_positive_loss > 0 and observed_positive_content > 0
    print("PASS weighted finite-depth fixtures at binary and odd primes")


def check_fixed_receiver_star():
    # With one long and two shorter coordinates whose lengths sum to at most
    # the local depth, the weighted Gram is a star. Directly enumerate all
    # three receiver columns using just the digits needed by its short arms.
    prime, ambient, lengths = 2, 2, (2, 1)
    q = Fraction(1, prime)
    vectors = tuple(product(range(prime**max(lengths)), repeat=ambient))
    observed = Counter()
    for central, first, second in product(vectors, repeat=3):
        arms = [max(0, length - valuation(pairing(central, arm), prime, length))
                for length, arm in zip(lengths, (first, second))]
        observed[max(arms)] += 1
    divisor = len(vectors)**3
    for threshold in range(1, max(lengths) + 1):
        probability = sum(count for value, count in observed.items() if value >= threshold)
        expected = sum(geometric_mass(q, ambient, e) *
                       (1 - q**sum(max(length - e - threshold + 1, 0) for length in lengths))
                       for e in range(max(lengths)))
        assert Fraction(probability, divisor) == expected
    print(f"PASS fixed-receiver star laws from {divisor:,} projected frames")


def partitions(total, maximum):
    if not total:
        yield ()
        return
    for top in range(min(total, maximum), 0, -1):
        for rest in partitions(total - top, top):
            yield (top,) + rest


def type_weight(q, lengths, imbalance):
    exponent = imbalance * sum(lengths)
    exponent += sum(sum(length >= j for length in lengths)**2
                    for j in range(1, max(lengths, default=0) + 1))
    denominator = prod(1 - q**j for multiplicity in Counter(lengths).values()
                       for j in range(1, multiplicity + 1))
    return q**exponent / denominator


def star_weight(q, lengths, z, ambient, threshold):
    """Sum the long-part offsets for one fixed short profile."""
    weight = Fraction(0)
    maximum = max(lengths, default=0)
    for t in range(maximum - threshold + 1):
        for offset in range(maximum - t - threshold + 1):
            viable = sum(max(length - offset - threshold - t + 1, 0)
                         for length in lengths)
            long_weight = q**(-z * offset) if offset else 1 / (1 - q**z)
            weight += geometric_mass(q, ambient, t) * (1 - q**viable) * long_weight
    return weight


def check_critical_coefficient():
    # Compute the coefficient by summing explicit short group profiles rather
    # than replacing their marked order distribution by a geometric law.
    cutoff, normalizer_depth = 16, 64
    for prime, delta, ambient, threshold in ((2, 0, 2, 1), (3, 1, 4, 1), (2, 1, 4, 2)):
        q = Fraction(1, prime)
        z, gamma = delta + 1, delta + 2
        normalizer = prod(1 - q**j for j in range(gamma + 1, normalizer_depth + 1))
        normalizer_tail = q**(normalizer_depth + 1) / (1 - q)
        total = sum(type_weight(q, lengths, gamma) *
                    star_weight(q, lengths, z, ambient, threshold)
                    for size in range(cutoff + 1)
                    for lengths in partitions(size, size))
        prefactor = (1 - q**z) * (1 - q**(z + 1)) / (1 - q)

        # The positive star weight is at most q^(-z * max(lengths)) /(1-q^z).
        # After multiplying the gamma-law, its mass is bounded by a constant
        # times the imbalance-one law. That law has mean group order 1/(1-q).
        c_ratio = 1 / prod(1 - q**j for j in range(2, gamma + 1))
        discarded = c_ratio * q**(cutoff + 1) / ((1 - q) * (1 - q**z))
        lower = prefactor * total * normalizer * (1 - normalizer_tail)
        upper = prefactor * (total * normalizer + discarded)

        wide_constant = q**((delta + 3) * threshold) * (1 - q**(delta + 2))
        wide_constant *= (1 - q**(delta + 3)) / ((1 - q) * (1 - q*q))
        proposed = wide_constant * (1 - q**ambient) / (1 - q**(ambient + delta + 3))
        assert lower <= proposed <= upper, (lower, proposed, upper)
        if (prime, delta, ambient, threshold) == (2, 0, 2, 1):
            assert proposed == Fraction(21, 124)
        print(f"Critical coefficient p={prime}, delta={delta}, d={ambient}, j={threshold} "
              f"in [{float(lower):.9f}, {float(upper):.9f}], closed value {proposed}")


if __name__ == "__main__":
    check_joint_projection()
    check_weighted_fixtures()
    check_fixed_receiver_star()
    check_critical_coefficient()
