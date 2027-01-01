# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks for communication-free Bell and shared-flag conversion."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import isqrt


@cache
def row_allocations(capacity, width):
    """List every row of nonnegative integer allocations with bounded sum."""
    if width == 0:
        return ((),)
    return tuple(
        (first,) + suffix
        for first in range(capacity + 1)
        for suffix in row_allocations(capacity - first, width - 1)
    )


@cache
def attainable_balanced_columns(capacity, source_flags, target_flags):
    """Find the maximal equal column sum by exact exhaustive addition of rows."""
    rows = row_allocations(capacity, target_flags)
    sums = {(0,) * target_flags}
    for _ in range(source_flags):
        sums = {
            tuple(x + y for x, y in zip(previous, row))
            for previous in sums
            for row in rows
        }
    return max(values[0] for values in sums if len(set(values)) == 1)


def check_conclusive_allocations():
    comparisons = 0
    for bell_in, bell_out, source_flags, target_flags in product(
        range(1, 10), range(1, 8), range(1, 5), range(1, 5)
    ):
        capacity = bell_in // bell_out
        if capacity > 3:
            continue
        common_sum = attainable_balanced_columns(
            capacity, source_flags, target_flags
        )
        enumerated = Fraction(bell_out * target_flags * common_sum,
                              source_flags * bell_in)
        predicted = Fraction(
            bell_out * target_flags * (source_flags * capacity // target_flags),
            source_flags * bell_in,
        )
        assert enumerated == predicted
        assert (predicted == 1) == (
            bell_in % bell_out == 0
            and source_flags * capacity % target_flags == 0
        )
        comparisons += 1
    print(f"PASS {comparisons} conclusive conversion laws via exhaustive integer allocations")


def wired_flags(bell_in, bell_out, source_flags, target_flags):
    """Read out successive Schmidt blocks and group their labels by residue."""
    capacity = bell_in // bell_out
    blocks = source_flags * capacity // target_flags * target_flags
    outcomes = Counter()
    for source_flag, schmidt_index in product(range(source_flags), range(bell_in)):
        row_block, within_block = divmod(schmidt_index, bell_out)
        index = source_flag * capacity + row_block
        if row_block < capacity and index < blocks:
            outcomes[index % target_flags, within_block] += 1
        else:
            outcomes[None] += 1
    return outcomes


def check_conclusive_circuit():
    outcomes = wired_flags(5, 2, 2, 3)
    assert outcomes[None] == 4
    assert all(outcomes[flag, index] == 1
               for flag, index in product(range(3), range(2)))
    assert Fraction(sum(outcomes.values()) - outcomes[None], 10) == Fraction(3, 5)
    assert wired_flags(2, 2, 2, 2)[None] == 0
    assert wired_flags(2, 2, 1, 2)[None] == 2
    print("PASS explicit matched-herald partitions and the one-ebit, one-flag separation")


def weyl_product(left, right, modulus):
    """Multiply Weyls with convention X^x Z^z and phases given by root exponents."""
    x_a, z_a, x_b, z_b, phase = left
    a_x, a_z, b_x, b_z, other_phase = right
    return tuple(value % modulus for value in (
        x_a + a_x, z_a + a_z, x_b + b_x, z_b + b_z,
        phase + other_phase + z_a * a_x + z_b * b_x,
    ))


def weyl_powers(generator, order, modulus):
    powers = [(0, 0, 0, 0, 0)]
    for _ in range(order - 1):
        powers.append(weyl_product(powers[-1], generator, modulus))
    assert weyl_product(powers[-1], generator, modulus) == powers[0]
    return powers


def stabilizer_group(generators, modulus):
    identity = (0, 0, 0, 0, 0)
    group = {identity}
    for generator, order in generators:
        group = {
            weyl_product(left, right, modulus)
            for left, right in product(group, weyl_powers(generator, order, modulus))
        }
    assert len({term[:4] for term in group}) == len(group)
    return group


def radical_signature(group, modulus):
    radical = {
        u
        for u in group
        if all((u[1] * v[0] - v[1] * u[0]) % modulus == 0 for v in group)
    }
    local_a = sum(u[2:4] == (0, 0) for u in radical)
    local_b = sum(u[:2] == (0, 0) for u in radical)
    bell = isqrt(len(group) // len(radical))
    flags = len(radical) // (local_a * local_b)
    assert bell**2 * len(radical) == len(group)
    assert flags * local_a * local_b == len(radical)
    return bell, flags


def ququart_density(group):
    imaginary_units = ((1, 0), (0, 1), (-1, 0), (0, -1))
    real = Counter()
    imaginary = Counter()
    for x_a, z_a, x_b, z_b, phase in group:
        for a, b in product(range(4), repeat=2):
            row = ((a + x_a) % 4, (b + x_b) % 4)
            entry = (row, (a, b))
            value = imaginary_units[(z_a * a + z_b * b + phase) % 4]
            real[entry] += value[0]
            imaginary[entry] += value[1]
    assert not any(imaginary.values())
    return {entry: Fraction(value, 16) for entry, value in real.items() if value}


def bell_projector(labels):
    mass = Fraction(1, len(labels))
    support = [(x, x) for x in labels]
    return {(row, column): mass for row, column in product(support, repeat=2)}


def decoded_bell_and_two_flags():
    """Encode Bell on parity and a shared bit in the quotient's X basis."""
    result = Counter()
    for parity_row, parity_column, row_a, row_b, col_a, col_b, phase in product(
        range(2), repeat=7
    ):
        row = (parity_row + 2 * row_a, parity_row + 2 * row_b)
        column = (parity_column + 2 * col_a, parity_column + 2 * col_b)
        sign = (-1)**(phase * (row_a + row_b + col_a + col_b))
        result[row, column] += Fraction(sign, 16)
    return {entry: value for entry, value in result.items() if value}


def moments(density):
    """Calculate two-copy purities and the third partial-transpose moment."""
    reductions = [Counter(), Counter()]
    transpose_a = {}
    for ((a, b), (c, d)), value in density.items():
        if b == d:
            reductions[0][a, c] += value
        if a == c:
            reductions[1][b, d] += value
        transpose_a[(c, b), (a, d)] = value

    purity = sum(value * value for value in density.values())
    local_a, local_b = (
        sum(value * value for value in matrix.values())
        for matrix in reductions
    )

    rows = {}
    for (row, col), value in transpose_a.items():
        rows.setdefault(row, []).append((col, value))
    third = sum(
        first * second * transpose_a.get((last, row), 0)
        for (row, col), first in transpose_a.items()
        for last, second in rows.get(col, ())
    )
    return purity, local_a, local_b, third


def check_ququart_sectors():
    flagged = stabilizer_group((
        ((1, 0, 1, 0, 0), 4),
        ((0, 2, 0, 2, 0), 2),
    ), 4)
    pure = stabilizer_group((
        ((2, 0, 2, 0, 0), 2),
        ((0, 1, 0, 3, 0), 4),
        ((0, 2, 0, 0, 0), 2),
    ), 4)

    graph_pair = stabilizer_group((
        ((1, 0, 2, 0, 0), 4),
        ((0, 2, 0, 3, 0), 4),
    ), 4)
    graph_support = [(x, 2 * x % 4) for x in range(4)]
    assert ququart_density(graph_pair) == {
        (row, column): Fraction(1, 4)
        for row, column in product(graph_support, repeat=2)
    }
    assert radical_signature(graph_pair, 4) == (2, 1)
    assert radical_signature(flagged, 4) == (2, 2)
    assert radical_signature(pure, 4) == (2, 1)
    assert ququart_density(flagged) == decoded_bell_and_two_flags()
    assert ququart_density(pure) == bell_projector((0, 2))
    assert moments(ququart_density(flagged)) == (
        Fraction(1, 2), Fraction(1, 4), Fraction(1, 4), Fraction(1, 16)
    )
    assert moments(ququart_density(pure)) == (
        Fraction(1), Fraction(1, 2), Fraction(1, 2), Fraction(1, 4)
    )
    for group in (flagged, pure, graph_pair):
        bell, flags = radical_signature(group, 4)
        purity, local_a, local_b, third = moments(ququart_density(group))
        assert purity**2 / third == bell**2
        assert third / (purity * local_a * local_b) == flags

    print("PASS exact ququart densities, radical signatures, and moment readout")


def pure_target_overlap(bell_in, bell_out):
    """Apply local move-to-block wires and discard the shared block indexes."""
    blocks = Counter(index // bell_out for index in range(bell_in))
    density = Counter()
    for size in blocks.values():
        for row, col in product(range(size), repeat=2):
            density[(row, row), (col, col)] += Fraction(1, bell_in)
    return sum(density.values(), Fraction(0)) / bell_out


def check_pure_bell_fidelity():
    for bell_in, bell_out in product(range(1, 13), repeat=2):
        quotient, remainder = divmod(bell_in, bell_out)
        expected = Fraction(quotient * bell_out**2 + remainder**2,
                            bell_in * bell_out)
        assert pure_target_overlap(bell_in, bell_out) == expected
    assert pure_target_overlap(4, 3) == Fraction(5, 6)
    print("PASS constructive Bell-only overlap for 144 dimensions, including 5/6 for 4 to 3")


def check_flagged_approximation_bound():
    """Check rational lower certificates for simple deterministic flag channels."""
    for bell_in, bell_out, source_flags, target_flags in product(
        range(1, 13), range(1, 13), range(1, 8), range(1, 8)
    ):
        upper = min(
            Fraction(1), Fraction(bell_in, bell_out),
            Fraction(source_flags * bell_in, target_flags * bell_out),
        )
        if bell_in >= bell_out:
            full_blocks = source_flags * (bell_in // bell_out)
            if target_flags <= full_blocks:
                # Use the deterministic channel which prepares an arbitrary
                # state on failure after a matched exact conclusive protocol.
                certificate = Fraction(
                    bell_out * target_flags * (full_blocks // target_flags),
                    source_flags * bell_in,
                )
            else:
                # Give every complete Bell block a distinct output flag.
                certificate = Fraction(
                    full_blocks**2 * bell_out,
                    target_flags * source_flags * bell_in,
                )
        else:
            bell_overlap = Fraction(bell_in, bell_out)
            if target_flags <= source_flags:
                # Balanced grouping, lower bounded using its smallest bin.
                flag_overlap = Fraction(
                    target_flags * (source_flags // target_flags), source_flags
                )
            else:
                flag_overlap = Fraction(source_flags, target_flags)
            certificate = bell_overlap * flag_overlap
        assert upper / 4 <= certificate <= upper

    print("PASS uniform quarter-factor fidelity certificates in 7056 cases")


if __name__ == "__main__":
    check_conclusive_allocations()
    check_conclusive_circuit()
    check_ququart_sectors()
    check_pure_bell_fidelity()
    check_flagged_approximation_bound()
