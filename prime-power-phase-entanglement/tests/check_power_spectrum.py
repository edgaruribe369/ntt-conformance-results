"""Independent exact checks for power-controlled entanglement spectra."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from fractions import Fraction as Q
from math import gcd, prod
from unittest import TestCase, main


def unit_kernel(p, a, k):
    if p != 2:
        return gcd(k, p - 1) * gcd(k, p ** (a - 1))
    if a == 1:
        return 1
    return gcd(k, 2) * gcd(k, 2 ** max(0, a - 2))


def prime_power_spectrum(p, a, k):
    """Map a positive Schmidt numerator (denominator p**a) to multiplicity."""
    h = (a + k - 1) // k
    result = Counter({p ** (a - h): 1})
    for valuation in range(h):
        units_exponent = a - k * valuation
        kernel = unit_kernel(p, units_exponent, k)
        size = kernel * p ** ((k - 1) * valuation)
        count = (p - 1) * p ** (units_exponent - 1) // kernel
        result[size] += count
    return result


def direct_spectrum(d, k):
    fibers = Counter(pow(x, k, d) for x in range(d))
    return Counter(fibers.values())


def tensor_spectra(local_spectra):
    result = Counter({1: 1})
    for local in local_spectra:
        result = Counter({
            key: sum(total * frequency
                     for size, total in result.items()
                     for atom, frequency in local.items() if size * atom == key)
            for key in {size * atom for size in result for atom in local}
        })
    return result


def concentration_failure(spectrum, d, target_rank):
    """Exact Vidal ceiling from blocks of equal sorted Schmidt coefficients."""
    candidate = Q(1)
    head_count = 0
    head_mass = Q(0)
    for numerator, count in sorted(spectrum.items(), reverse=True):
        # Within this block the ratio is linear fractional and monotone.
        take = min(count, target_rank - 1 - head_count)
        head_count += take
        head_mass += Q(take * numerator, d)
        candidate = min(candidate, (1 - head_mass) / (1 - Q(head_count, target_rank)))
        if head_count == target_rank - 1:
            break
    return 1 - candidate


class PowerSpectrumChecks(TestCase):
    def test_exact_fibers_over_odd_and_even_prime_powers(self):
        for prime in (2, 3, 5, 7, 11):
            for exponent in range(1, 9):
                d = prime ** exponent
                if d > 6000:
                    break
                for power in (1, 2, 3, 4, 5, 6, 8, 9, 12, 18, 24):
                    self.assertEqual(prime_power_spectrum(prime, exponent, power),
                                     direct_spectrum(d, power))

    def test_chinese_remainder_spectrum_tensorizes(self):
        factor_lists = (
            ((2, 3), (3, 2)),
            ((2, 4), (5, 2)),
            ((3, 2), (5, 1), (7, 1)),
        )
        for factors in factor_lists:
            d = prod(p ** a for p, a in factors)
            for k in range(1, 11):
                local = [prime_power_spectrum(prime, exponent, k)
                         for prime, exponent in factors]
                self.assertEqual(tensor_spectra(local), direct_spectrum(d, k))

    def test_critical_second_moment_for_an_odd_prime_square_phase(self):
        for prime in (3, 5, 7):
            for exponent in range(1, 25):
                h = (exponent + 1) // 2
                spectrum = prime_power_spectrum(prime, exponent, 2)
                moment = sum(Q(count * size * size, prime ** (2 * exponent))
                             for size, count in spectrum.items())
                prefactor = 1 + 2 * h * Q(prime - 1, prime) * prime ** (2 * h - exponent)
                self.assertEqual(moment, prefactor / prime ** (2 * h))

    def test_minimum_entropy_exact_winner(self):
        for prime in (2, 3, 5, 7, 11):
            for exponent in range(1, 31):
                for power in range(2, 31):
                    h = (exponent + power - 1) // power
                    residue = power * h - exponent
                    if prime == 2:
                        boost = 2 if power == 2 and exponent >= 3 and exponent % 2 else 1
                    else:
                        p_part = power
                        order = 0
                        while p_part % prime == 0:
                            order += 1
                            p_part //= prime
                        boost = gcd(power, prime - 1) if power - residue <= order + 1 else 1
                    self.assertEqual(max(prime_power_spectrum(prime, exponent, power)),
                                     boost * prime ** (exponent - h))

    def test_concentration_sawtooth_prefactor_in_an_exact_rate_family(self):
        # p=3, k=2, R=3/4, a divisible by 4. Then T0=a/4 and y=2.
        for exponent in range(16, 65, 4):
            d = 3 ** exponent
            target = 3 ** (3 * exponent // 4)
            spectrum = prime_power_spectrum(3, exponent, 2)
            failure = concentration_failure(spectrum, d, target)
            cutoff = exponent // 4
            leading = Q(5, 8 * 3 ** cutoff)
            error_scale = Q(1, 3 ** (2 * cutoff)) + Q(1, target)
            self.assertLessEqual(abs(failure - leading), error_scale)


if __name__ == "__main__":
    main()
