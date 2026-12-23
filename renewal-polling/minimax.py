# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact normalized scheduling calculations. No network calls or client operations."""

from fractions import Fraction as F


def attempt_mass(q):
    """Given increasing normalized thresholds ending at 1, return first-attempt masses."""
    s = F(1)
    y = F(0)
    masses = []
    for x in q:
        if not y < x <= 1:
            raise ValueError("thresholds must increase from zero")
        masses.append(x * s)
        s *= 1 - x
        y = x
    if s != 0:
        raise ValueError("last threshold must be one")
    return tuple(masses)


def gaps(q):
    return tuple(x - y for x, y in zip(q, (F(0),) + tuple(q)))


def synchronized(m, delta):
    """Minimize the largest first-attempt mass with m opportunities and gap <= delta.

    delta should be a rational number, such as Fraction(1, 12).
    Return (peak, thresholds, prefix_length, pivot_index), indices counted from one.
    """
    d = F(delta)
    if type(m) is not int or m < 1 or not 0 < d <= 1 or d * m < 1:
        raise ValueError("need m >= 1, 0 < delta <= 1 and m*delta >= 1")
    # Compare to r through x(x+d) >= d on x>0, avoiding square roots.
    j, t = m, F(1)
    while j > 1 and t > d and (t - d) * t >= d:
        j, t = j - 1, t - d
    assert t > 0 and t * (t + d) >= d
    # Products after clipping to 1 vanish, so stop at the first zero.
    best, ell, P = F(0), None, F(1)
    for k in range(j):
        if k * d >= 1:
            break
        if k:
            P *= 1 - k*d
        score = P / (1 / t + j - 1 - k)
        if score > best:
            best, ell = score, k
    q = tuple(i*d if i <= ell else
              1 / (1 / t + j - i) if i <= j else
              1 - (m-i)*d for i in range(1, m + 1))
    return best, q, ell, j


def density_chain(r, depth):
    """Finite prefix at a rational root r in (0,1/2).

    Return (delta, theoretical infimum, truncated schedule, exact multiplier).
    Increase depth until the first interval fits and the multiplier is tolerable.
    """
    r = F(r)
    if type(depth) is not int or depth < 0 or not 0 < r < F(1, 2):
        raise ValueError("need 0 < r < 1/2 and integer depth >= 0")
    delta, M = r*r / (1 - r), 1 / (2*r)
    x = r
    prefix = [x]
    for _ in range(depth):
        x = (1 - 2*r)*x/(1 - x)
        prefix.append(x)
    if x > delta:
        raise ValueError("prefix too short to satisfy the maximum gap")
    C = (1 - x)/(1 - M*x)
    q = list(reversed(prefix))
    while q[-1] < 1:
        q.append(min(F(1), q[-1]+delta))
    return delta, M, tuple(q), C
