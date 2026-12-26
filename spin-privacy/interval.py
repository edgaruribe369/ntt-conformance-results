# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Certify D_parallel(n) > D_perpendicular(n) at p=1/9 for 16 <= n <= 2100.

Python 3.10 or later. No dependencies. Run with python interval.py.
Only integer arithmetic is used, including for signs in Q(sqrt(2)).
"""

import argparse
from math import comb, isqrt


def positive(a, b):
    """Return whether a + b sqrt(2) is positive for integers a and b."""
    if a >= 0 and b >= 0:
        return a + b > 0
    if a <= 0 and b <= 0:
        return False
    return (a * a > 2 * b * b) == (a > 0)


def list_size(n):
    """A witness, with no assertion of optimality. Take the integer part of
    (5/3) (60/31)^n / sqrt(n+21) using an exact floor square root.
    """
    return isqrt((25 * 3600**n) // (9 * (n + 21) * 961**n))


def lower(n, size=None):
    """D_parallel(n) is at least the returned integer divided by 12**n.

    With k active positions and i minority signs among them, each individual
    sign string has joint probability 3**(n-k) * 5**(k-i) / 12**n for this
    axis string. There are C(k,i) * 2**(n-k) such signs and C(n,k) choices
    of this kind of axis string. A common list size charges every replacement
    size / 2**n, regardless of its distribution on axis strings.
    """
    if size is None:
        size = list_size(n)
    assert 0 < size <= 2**n

    # At the cutoff ell, width = C(k,ell), weight = 5**(k-ell).
    # count and mass are the sums of C(k,i) and C(k,i)*5**(k-i)
    # respectively over the layers i < ell. Start with k = 0.
    ell = count = mass = total = 0
    width = weight = multiplicity = 1
    for k in range(n + 1):
        if k:
            multiplicity = multiplicity * (n - k + 1) // k
            # Pascal update at the old cutoff. The excluded boundary
            # consists of extensions of C(k-1,ell-1) strings.
            left = width * ell // (k - ell)
            count = 2 * count - left
            weight *= 5
            mass = 6 * mass - left * weight
            width += left

            # Adding one sign moves the uniform quantile by zero or one.
            if ((count + width) << (n - k)) < size:
                count += width
                mass += width * weight
                width = width * (k - ell) // (ell + 1)
                weight //= 5
                ell += 1

        remaining = size - (count << (n - k))
        assert 0 <= remaining <= (width << (n - k))
        selected = (mass << (n - k)) + remaining * weight
        # Horner evaluation supplies 3**(n-k) for this row.
        total = 3 * total + multiplicity * selected
    return total - size * 6**n


def perpendicular(m):
    """Exact D_perpendicular(m) = (a + b sqrt(2)) / 6**m."""
    a = b = y = 0
    x = multiplicity = 1
    for _ in range(m):
        x, y = 3 * x + 2 * y, x + 3 * y
    uniform = 3**m
    for j in range(m, 0, -1):
        # x + y sqrt(2) = (3+sqrt(2))**j * (3-sqrt(2))**(m-j).
        # As j decreases, only the initial segment can exceed uniform.
        if not positive(x - uniform, y):
            break
        a += multiplicity * (x - uniform)
        b += multiplicity * y
        # Multiply by (3-sqrt(2))/(3+sqrt(2)) = (11-6 sqrt(2))/7.
        x, y = (11 * x - 12 * y) // 7, (11 * y - 6 * x) // 7
        multiplicity = multiplicity * j // (m + 1 - j)
    assert not positive(x - uniform, y)
    return a, b


def self_test():
    """Check all 254 nonempty list sizes at lengths 1 through 7."""
    for n in range(1, 8):
        # Direct sorting for one representative of each axis type.
        rows = []
        for k in range(n + 1):
            row = [3**(n-k) * 5**(k - (z % (1 << k)).bit_count())
                   for z in range(1 << n)]
            rows.append(sorted(row, reverse=True))
        exact = 0
        for size in range(1, (1 << n) + 1):
            exact += sum(comb(n, k) * row[size - 1] for k, row in enumerate(rows))
            assert lower(n, size) == exact - size * 6**n
        assert exact == 12**n

        # Direct multiplication and summation over all sign strings.
        a = b = 0
        for z in range(1 << n):
            x, y = 1, 0
            for i in range(n):
                sign = 1 if z & (1 << i) else -1
                x, y = 3 * x + 2 * sign * y, sign * x + 3 * y
            if positive(x - 3**n, y):
                a += x - 3**n
                b += y
        assert (a, b) == perpendicular(n)


def check(max_n=2100, compress=True):
    """Use monotonicity under discarding uses to cover intervals [n,m]."""
    if not __debug__:
        raise SystemExit('Run without -O so that all checks are active.')
    if max_n < 16:
        raise ValueError('Specify a final block length of at least 16.')
    self_test()
    n, intervals = 16, 0
    while n <= max_n:
        m = min(max_n, n + n // 30) if compress and n >= 60 else n
        t = lower(n)
        a, b = perpendicular(m)
        # Multiply the desired strict inequality by 2**n * 6**m.
        assert positive(t * 6**(m - n) - (a << n), -(b << n)), (n, m)
        intervals += 1
        n = m + 1
    print(f'PASS 16..{max_n} ({max_n - 15} lengths, {intervals} intervals)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, default=2100)
    parser.add_argument('--individual', action='store_true',
                        help='compare each pair of block lengths separately')
    args = parser.parse_args()
    check(args.through, not args.individual)
