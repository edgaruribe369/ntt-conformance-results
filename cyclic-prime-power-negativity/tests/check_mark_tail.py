# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check the random marked-cokernel order tail by exact partition weights."""

from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import prod


@cache
def phi(prime, count):
    return prod(1 - Fraction(1, prime**j) for j in range(1, count + 1))


def finite_width_weight(prime, columns, excess, parts):
    heights = tuple(sum(part >= j for part in parts) for j in range(1, max(parts, default=0) + 1))
    first_height = heights[0] if heights else 0
    valuation = sum(height*(height + excess) for height in heights)
    jumps = tuple(height - successor for height, successor in zip(heights, heights[1:] + (0,)))
    factor = phi(prime, columns)*phi(prime, columns + excess)/(
        phi(prime, excess)*phi(prime, columns - first_height)
        * prod(phi(prime, jump) for jump in jumps)
    )
    return factor / prime**valuation


def check_marked_order_tails():
    checks = 0
    for prime in (2, 3, 5):
        for columns in (1, 2, 3):
            for excess in (0, 2, 4):
                width = 10
                pmf = [
                    (parts, finite_width_weight(prime, columns, excess, parts))
                    for parts in combinations_with_replacement(range(width + 1), columns)
                ]
                unseen = 1 - sum(weight for _, weight in pmf)
                assert 0 < unseen < Fraction(1, 1000)
                for threshold in range(1, 5):
                    observed = sum(
                        weight * (1 - Fraction(1, prime**sum(
                            max(part - threshold + 1, 0) for part in parts
                        )))
                        for parts, weight in pmf
                    )
                    # For a random representative U, v_p(U) has ratio p^-columns.
                    # The restricted top row after fixing U has minimum
                    # valuation of excess+1 independent Haar scalars.
                    exact = Fraction(1, prime**((excess + 1)*threshold)) * (
                        1 - Fraction(1, prime**columns)
                    ) / (1 - Fraction(1, prime**(columns + excess + 1)))
                    assert observed <= exact <= observed + unseen
                    assert observed > 0
                    checks += 1
    print(f"PASS {checks} exact rational certified enclosures of the marked-order law")


if __name__ == "__main__":
    check_marked_order_tails()
