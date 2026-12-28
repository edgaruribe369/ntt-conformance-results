"""Validate sorted ancillary spectral tails and rate examples."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, fsum, log, sqrt


@dataclass(frozen=True)
class Spectrum:
    """Spectrum encoded by descending integer eigenvalues and cumulative counts."""

    values: tuple
    counts: tuple
    masses: tuple
    denominator: int

    @property
    def dim(self):
        return self.counts[-1]

    def prefix_numerator(self, count):
        assert 0 <= count <= self.dim
        if count == 0:
            return 0
        index = bisect_left(self.counts, count)
        before_count = self.counts[index - 1] if index else 0
        before_mass = self.masses[index - 1] if index else 0
        return before_mass + (count - before_count) * self.values[index]

    def bottom_numerator(self, count):
        return self.denominator - self.prefix_numerator(self.dim - count)

    def layer_suffix_numerator(self, rank):
        assert 1 <= rank <= self.dim
        value = self.values[bisect_left(self.counts, rank)]
        return rank * value + self.bottom_numerator(self.dim - rank)


@lru_cache(maxsize=16)
def iid_spectrum(weights, copies):
    """Build a product spectrum by multinomial types, merging exact ties."""
    assert copies >= 1 and len(weights) >= 2 and min(weights) > 0
    whole = sum(weights)
    powers = [[pow(weight, j) for j in range(copies + 1)] for weight in weights]
    levels = {}

    def visit(index, rest, eigenvalue, multiplicity):
        if index == len(weights) - 1:
            entry = eigenvalue * powers[index][rest]
            levels[entry] = levels.get(entry, 0) + multiplicity
            return
        choose = 1
        for count in range(rest + 1):
            visit(index + 1, rest - count, eigenvalue * powers[index][count],
                  multiplicity * choose)
            if count < rest:
                choose = choose * (rest - count) // (count + 1)

    visit(0, copies, 1, 1)
    values = sorted(levels, reverse=True)
    counts = []
    masses = []
    count = mass = 0
    for value in values:
        count += levels[value]
        mass += value * levels[value]
        counts.append(count)
        masses.append(mass)
    assert count == len(weights)**copies
    assert mass == whole**copies
    return Spectrum(tuple(values), tuple(counts), tuple(masses), mass)


def reverse_kl(weights):
    size = len(weights)
    return fsum(log(sum(weights) / (size * g)) for g in weights) / size


def exponent(numerator, denominator, copies):
    assert 0 < numerator <= denominator
    return (log(denominator) - log(numerator)) / copies


def validate_spectral_arithmetic():
    tested = 0
    for weight in ((1, 4), (2, 2, 1), (3, 2, 1), (1, 1, 1), (2, 3, 5, 2)):
        for copies in range(1, 5):
            value = iid_spectrum(weight, copies)
            explicit = sorted(
                (_product(word) for word in product(weight, repeat=copies)),
                reverse=True,
            )
            suffix_weights = [
                (j + 1) * (v - (explicit[j + 1] if j + 1 < len(explicit) else 0))
                for j, v in enumerate(explicit)
            ]
            assert sum(suffix_weights) == value.denominator
            for r, eigenvalue in enumerate(explicit, 1):
                assert value.prefix_numerator(r) == sum(explicit[:r])
                assert value.bottom_numerator(r) == sum(explicit[-r:])
                assert value.layer_suffix_numerator(r) == sum(suffix_weights[r - 1:])
                assert value.layer_suffix_numerator(r) == r * eigenvalue + sum(explicit[r:])
                tested += 1
    print(f"{tested} exact prefix, suffix, and spectral-layer comparisons passed.")


def _product(seq):
    value = 1
    for g in seq:
        value *= g
    return value


def exponent_examples():
    for weights, lengths in [
        ((4, 1), (32, 64, 128, 256, 512, 1024, 4096)),
        ((13, 7), (64, 128, 256, 512, 1024, 4096)),
        ((3, 2, 1), (32, 64, 128, 256)),
    ]:
        print(f"weights={weights}, reverse divergence {reverse_kl(weights):.8f} nats")
        for m in lengths:
            spectrum = iid_spectrum(weights, m)
            n = m * m
            k = n + 1
            r = spectrum.dim // k
            upper_tail = spectrum.denominator - spectrum.prefix_numerator(r)
            bottom_half = spectrum.bottom_numerator(spectrum.dim // 2)
            layer_suffix = spectrum.layer_suffix_numerator((spectrum.dim + 1)//2)
            assert layer_suffix >= bottom_half
            print(f"  m={m:4d}, n={n:7d}: top-cap omitted exponent "
                  f"{exponent(upper_tail, spectrum.denominator, m):.8f}, "
                  f"bottom-half {exponent(bottom_half, spectrum.denominator, m):.8f}, "
                  f"layer suffix {exponent(layer_suffix, spectrum.denominator, m):.8f}")


if __name__ == "__main__":
    validate_spectral_arithmetic()
    exponent_examples()
