# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check profile, purity and limiting probabilities using exact fractions."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import prod


@cache
def phi(p, n):
    return prod(1 - Fraction(1, p**j) for j in range(1, n + 1))


@cache
def pi_product(p, n):
    return prod(1 + Fraction(1, p**j) for j in range(1, n + 1))


def isotropic_count(p, n, k):
    return prod(Fraction(p**(2 * (n - i)) - 1, p**(k - i) - 1)
                for i in range(k))


def first_stabilizer_law(p, a, b):
    count = prod(p**j + 1 for j in range(1, a + b + 1))
    result = {}
    for e in range(a + 1):
        isometries = p**(e * e) * prod(p**(2 * j) - 1 for j in range(1, e + 1))
        result[a - e] = (isotropic_count(p, a, a - e)
                         * isotropic_count(p, b, b - e) * isometries / Fraction(count))
    return result


@cache
def rectangular_law(p, m, delta):
    result = {}
    for r in range(m + 1):
        count = prod(Fraction(p**m - p**i, p**r - p**i) for i in range(r))
        count *= prod(p**(m + delta) - p**i for i in range(m - r))
        result[r] = Fraction(count, p**(m * (m + delta)))
        product_form = (phi(p, m) * phi(p, m + delta)
                        / (p**(r * (r + delta)) * phi(p, m - r)
                           * phi(p, r) * phi(p, r + delta)))
        assert result[r] == product_form
    assert sum(result.values()) == 1
    return result


def extend_profiles(p, delta, depth, first):
    result = {(r,): mass for r, mass in first.items()}
    for _ in range(1, depth):
        result = {path + (r,): mass * step
                  for path, mass in result.items()
                  for r, step in rectangular_law(p, path[-1], delta).items()}
    assert sum(result.values()) == 1
    return result


def deficit_law(profiles):
    result = defaultdict(Fraction)
    for path, mass in profiles.items():
        result[sum(path)] += mass
    return result


def variation(left, right):
    return sum(abs(left.get(key, 0) - right.get(key, 0))
               for key in left.keys() | right.keys()) / 2


def check_finite_profiles():
    cases = 0
    for p in (2, 3, 5):
        for a in range(1, 5):
            for delta in range(3):
                b = a + delta
                for s in range(1, 5):
                    mu = extend_profiles(p, delta, s, first_stabilizer_law(p, a, b))
                    nu = extend_profiles(p, delta, s, rectangular_law(p, a, delta))
                    for path, mass in mu.items():
                        expected = (pi_product(p, a) * pi_product(p, b)
                                    / (pi_product(p, a - path[0])
                                       * pi_product(p, a + b)))
                        assert mass == nu[path] * expected
                    mu_deficit = deficit_law(mu)
                    expected_tv = (phi(p, b) / phi(p, delta)
                                   * (1 - pi_product(p, b) / pi_product(p, a + b)))
                    assert variation(mu, nu) == expected_tv
                    assert variation(mu_deficit, deficit_law(nu)) == expected_tv
                    assert expected_tv <= Fraction(1, p**b * (p - 1))
                    expected_purity = 1 + Fraction(p**(2*a) - 1, 1 + p**(a+b)) * sum(
                        Fraction(1, p**(delta*j)) for j in range(s)
                    )
                    assert sum(p**h * mass for h, mass in mu_deficit.items()) == expected_purity
                    cases += 1
                for m in range(a):
                    smaller = rectangular_law(p, m, delta)
                    larger = rectangular_law(p, m + 1, delta)
                    assert all(sum(smaller[i] for i in range(r + 1))
                               >= sum(larger[i] for i in range(r + 1))
                               for r in range(m + 1))
    print(f"{cases} exact finite profile, total variation and purity cases passed")


def geometric_sum(p, low, high, last):
    """Compute a finite geometric convolution up to degree last."""
    coefficients = [Fraction(1)] + [Fraction(0)] * last
    for j in range(low, high + 1):
        q = Fraction(1, p**j)
        for h in range(1, last + 1):
            coefficients[h] += q * coefficients[h - 1]
        coefficients = [(1 - q) * value for value in coefficients]
    return coefficients


def check_p_adic_limits():
    last = 12
    high = 32
    for p in (2, 3, 5):
        truncation_error = Fraction(1, p**high * (p - 1))
        phi_high = phi(p, high)
        for delta in range(3):
            coefficients = geometric_sum(p, delta + 1, high, last)
            for h, coefficient in enumerate(coefficients):
                closed_form = (phi_high / (phi(p, delta) * phi(p, h))
                               * Fraction(1, p**((delta + 1)*h)))
                # The omitted product's deviation from one is bounded by
                # the sum of the omitted powers.
                assert abs(closed_form - coefficient) <= 2 * truncation_error
            for a in range(1, 5):
                b = a + delta
                mu = first_stabilizer_law(p, a, b)
                pi = {r: phi_high / (phi(p, r) * phi(p, r + delta)
                                      * p**(r * (r + delta)))
                      for r in range(a + 1)}
                approx_c = (phi(p*p, b) / phi(p*p, high)
                            * pi_product(p, high) / pi_product(p, a + b))
                positive_excess = sum(max(mu[r] - pi[r], 0) for r in mu)
                assert pi[0] * (approx_c - 1) <= positive_excess <= approx_c - 1
                assert approx_c - 1 >= Fraction(1, p**(a + b + 1))
    print("Nine geometric convolution cases and 36 width comparison cases passed")


if __name__ == "__main__":
    check_finite_profiles()
    check_p_adic_limits()
