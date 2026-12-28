"""Exact rational evaluation of the regular SU(3) fixed-irrep certificate."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction


def certificate(gap):
    """Return the proved lower relative excess for Dynkin weight (gap, gap)."""
    assert gap >= 8
    delta = Fraction(3, 2 * gap)
    dimension = (gap + 1) ** 3
    cap_lower = Fraction(2, 3) * delta**3
    capacity = 1 - 1 / (cap_lower * dimension)
    reciprocal_squared = (1 - 2 * delta) ** (4 * gap)
    return max(0, capacity)**2 * reciprocal_squared / 8


if __name__ == "__main__":
    value = certificate(1000)
    assert Fraction(233, 10**9) < value < Fraction(234, 10**9)
    print(f"N=1000: fixed SU(3) irrep relative excess is at least {float(value):.10g}")
