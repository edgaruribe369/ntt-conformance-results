"""Independent deterministic and sampled checks of the critical Fisher limit."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from bisect import bisect_right
from fractions import Fraction
from math import acos, factorial, pi, prod, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import eval_genlaguerre, gammaln
from scipy.stats import poisson


def positive(value):
    return max(value, 0.0)


def circle_cdf(value, kappa):
    """Area of intersection with the unit disk, normalized by pi."""
    if value <= 0:
        return 0.0
    offset = sqrt(kappa)
    radius = sqrt(value)
    if radius >= 1 + offset:
        return 1.0
    if offset >= 1 + radius:
        return 0.0
    if offset + radius <= 1:
        return value

    def clipped_acos(cosine):
        return acos(min(1.0, max(-1.0, cosine)))

    unit_angle = clipped_acos((kappa + 1 - value) / (2 * offset))
    shifted_angle = clipped_acos((kappa + value - 1) / (2 * offset * radius))
    twice_lens_triangle = sqrt(positive((1 + radius - offset) * (1 + offset - radius)
                                       * (offset + radius - 1) * (1 + radius + offset)))
    area = unit_angle + value * shifted_angle - twice_lens_triangle / 2
    return min(1.0, positive(area / pi))


def limit_fraction(kappa):
    """Numerically integrate the critical fraction using the disk geometry."""
    root = sqrt(kappa)
    lower = (root - 1)**2
    upper = (root + 1)**2
    if kappa < 1:
        # Subtract the uniform survival terms within their joint support.
        # This avoids subtracting nearly equal full first moments.
        def difference(value):
            survival = 1 - circle_cdf(value, kappa)
            uniform = positive(1 - value)
            return (survival - uniform) * (survival + uniform)
        integral = quad(difference, lower, upper, points=[1.0],
                        epsabs=1e-13, epsrel=1e-11)[0]
        return integral / kappa
    def loss_integrand(value):
        distribution = circle_cdf(value, kappa)
        return distribution * (1 - distribution)
    gap_half = quad(loss_integrand, lower, upper, epsabs=1e-12, epsrel=1e-11)[0]
    return 1 - (gap_half - 1 / 6) / kappa


def partitions(total, slots, ceiling):
    if slots == 1:
        if total <= ceiling:
            yield (total,)
        return
    smallest = (total + slots - 1) // slots
    for head in range(min(ceiling, total), smallest - 1, -1):
        for tail in partitions(total - head, slots - 1, head):
            yield (head,) + tail


def row_gaps(rows, dimension):
    return sum((dimension - 2*j - 1) * length for j, length in enumerate(rows))


def exact_fixed_fraction(dimension, copies):
    """Integer hook-length and Weyl benchmark, enumerating small shapes."""
    factorials = [factorial(k) for k in range(copies + dimension)]
    unitary_denominator = prod(factorials[:dimension])
    word_count = 0
    weighted_gaps = 0
    for shape in partitions(copies, dimension, copies):
        shifted = [width + dimension - 1 - index for index, width in enumerate(shape)]
        vandermonde = prod(shifted[i] - shifted[j]
                           for i in range(dimension) for j in range(i + 1, dimension))
        unitary, remainder_u = divmod(vandermonde, unitary_denominator)
        symmetric, remainder_s = divmod(factorials[copies] * vandermonde,
                                         prod(factorials[x] for x in shifted))
        assert remainder_s == remainder_u == 0
        mass = unitary * symmetric
        word_count += mass
        weighted_gaps += mass * row_gaps(shape, dimension)
    assert word_count == dimension**copies
    loss = Fraction(dimension * weighted_gaps, word_count * copies * (dimension**2 - 1))
    return 1 - loss


def charlier_amplitudes(dimension, mean, cutoff):
    """Poisson-weighted orthonormal Charlier polynomials on integer sites."""
    # Normalized Charlier functions are displacement-matrix elements.
    # The equivalent Laguerre form avoids loss of orthogonality from
    # forward recurrence in polynomial degree far into the tails.
    sites = np.arange(cutoff + 1)[:, None]
    degrees = np.arange(dimension)[None, :]
    lesser = np.minimum(sites, degrees)
    greater = np.maximum(sites, degrees)
    difference = greater - lesser
    laguerre = eval_genlaguerre(lesser, difference, mean)
    sign = np.where((sites < degrees) & (difference % 2 == 1), -1., 1.)
    log_prefactor = (-mean + difference * np.log(mean)
                     + gammaln(lesser + 1) - gammaln(greater + 1)) / 2
    with np.errstate(divide="ignore"):
        amplitude = sign * np.sign(laguerre) * np.exp(log_prefactor + np.log(np.abs(laguerre)))
    return amplitude


def poissonized_fraction(dimension, copies):
    """Evaluate the Charlier projection's pair gaps by occupation moments.

    The Poissonized total Fisher trace is divided by the ideal trace at the
    mean count. The cutoff controls a deterministic tail bound and the
    observed Gram-matrix residual checks floating-point orthogonality.
    """
    mean = copies / dimension
    edge = (sqrt(mean) + sqrt(dimension))**2
    cutoff = int(np.ceil(edge + 14 * sqrt(edge) + 20))
    amplitude = charlier_amplitudes(dimension, mean, cutoff)
    gram = amplitude.T @ amplitude
    np.testing.assert_allclose(gram, np.eye(dimension), atol=2e-10)
    occupied = np.sum(amplitude**2, axis=1)
    exact_first_moment = copies + dimension * (dimension - 1) / 2
    first_moment = occupied @ np.arange(cutoff + 1)
    # Clipping a particle at the cutoff changes each incident gap by
    # at most its own overshoot. The missing first moment bounds the
    # mean sum of overshoots, up to floating-point residuals.
    fractional_tail_bound = dimension * (dimension - 1) * abs(exact_first_moment - first_moment)
    fractional_tail_bound /= copies * (dimension**2 - 1)
    assert fractional_tail_bound < 2e-10

    prefix = np.zeros((dimension, dimension))
    pair_gaps = 0.0
    for row in amplitude[:-1]:
        prefix += np.outer(row, row)
        count_mean = np.trace(prefix)
        count_variance = count_mean - np.sum(prefix**2)
        pair_gaps += count_mean * (dimension - count_mean) - count_variance
    shift_gaps = dimension * (dimension**2 - 1) / 6
    return 1 - dimension * (pair_gaps - shift_gaps) / (copies * (dimension**2 - 1))


def insert_symbol(rows, symbol):
    for row in rows:
        column = bisect_right(row, symbol)
        if column == len(row):
            row.append(symbol)
            return
        row[column], symbol = symbol, row[column]
    rows.append([symbol])


def shape_gaps_at(word, dimension, first_count):
    """Compute two gaps on the same random word by ordinary row insertion."""
    rows = []
    first_gap = 0
    for index, symbol in enumerate(word, 1):
        insert_symbol(rows, symbol)
        if index == first_count:
            first_gap = row_gaps([len(row) for row in rows], dimension)
    assert len(rows) <= dimension
    final_gap = row_gaps([len(row) for row in rows], dimension)
    return first_gap, final_gap


def sample_coupled(dimension, copies, repeats, seed):
    rng = np.random.default_rng(seed)
    samples = np.empty((repeats, 2))
    for trial, poisson_count in enumerate(rng.poisson(copies, repeats)):
        shorter, longer = sorted((copies, poisson_count))
        word = rng.integers(dimension, size=longer).tolist()
        first, second = shape_gaps_at(word, dimension, shorter)
        assert abs(second - first) <= (dimension - 1) * abs(poisson_count - copies)
        fixed_gap, poisson_gap = (first, second) if copies <= poisson_count else (second, first)
        samples[trial] = 1 - dimension * np.array([fixed_gap, poisson_gap]) / (copies * (dimension**2 - 1))
    estimates = np.column_stack((samples, samples[:, 0] - samples[:, 1]))
    return estimates.mean(axis=0), estimates.std(axis=0, ddof=1) / sqrt(repeats)


def check_limit_formula():
    one = 1 / 3 + 64 / (27 * pi**2)
    np.testing.assert_allclose(limit_fraction(1.0), one, atol=2e-12)
    small_kappa = 1e-4
    small = limit_fraction(small_kappa) / sqrt(small_kappa)
    large_kappa = 1e4
    large = (1 - limit_fraction(large_kappa)) * sqrt(large_kappa)
    np.testing.assert_allclose(small, 256 / (27 * pi**2) - sqrt(small_kappa) / 2, rtol=2e-5)
    np.testing.assert_allclose(large, 256 / (45 * pi**2) - 1 / (6 * sqrt(large_kappa)), rtol=4e-6)
    values = [limit_fraction(kappa) for kappa in (.01, .0625, .25, 1., 4., 16., 100.)]
    assert all(before < after for before, after in zip(values, values[1:]))
    print("Critical limits: " + ", ".join(f"{value:.8f}" for value in values))
    print(f"Endpoint checks: f(1)={one:.10f}, f(0.0001)/0.01={small:.8f}, "
          f"100*(1-f(10000))={large:.8f}")


def check_poissonized():
    for dimension, copies in ((2, 2), (3, 2), (3, 9), (4, 16)):
        fixed = exact_fixed_fraction(dimension, copies)
        result = poissonized_fraction(dimension, copies)
        cutoff = int(poisson.ppf(1 - 1e-12, copies))
        direct = sum(count * float(exact_fixed_fraction(dimension, count))
                     * poisson.pmf(count, copies) / copies for count in range(1, cutoff + 1))
        np.testing.assert_allclose(result, direct, atol=2e-11)
        print(f"Small shape check: d={dimension}, n={copies}, fixed={fixed}, Poisson={result:.8f}")
    for kappa in (.25, 1., 4.):
        limit = limit_fraction(kappa)
        computed = [poissonized_fraction(dimension, int(kappa * dimension**2))
                    for dimension in (8, 16, 32, 64, 128)]
        assert abs(computed[-1] - limit) < abs(computed[0] - limit)
        assert abs(computed[-1] - limit) < .002
        print(f"kappa={kappa:g}, limiting fraction={limit:.8f}; Charlier d=8,16,32,64,128: "
              + ", ".join(f"{value:.8f}" for value in computed))


def check_sampling():
    for dimension, copies, repeats, seed in ((12, 144, 1200, 28127),
                                               (24, 576, 1200, 28128),
                                               (48, 2304, 800, 28129)):
        means, stderr = sample_coupled(dimension, copies, repeats, seed)
        reference = poissonized_fraction(dimension, copies)
        assert abs(means[1] - reference) < 5 * stderr[1]
        assert abs(means[2]) < (dimension / (dimension + 1)) / sqrt(copies)
        print(f"RSK d={dimension}, n={copies}, {repeats} trials: fixed={means[0]:.8f} "
              f"+/- {stderr[0]:.8f} SE; poisson={means[1]:.8f} "
              f"+/- {stderr[1]:.8f} SE; paired difference={means[2]:.8f} "
              f"+/- {stderr[2]:.8f} SE")


def check_bounded_differences():
    rng = np.random.default_rng(28130)
    completed = 0
    for dimension, copies in ((3, 8), (7, 32), (16, 100)):
        for _ in range(100):
            word = rng.integers(dimension, size=copies)
            changed = word.copy()
            location = rng.integers(copies)
            changed[location] = (word[location] + rng.integers(1, dimension)) % dimension
            prefix = np.zeros((2, dimension), dtype=int)
            for idx, sequence in enumerate((word, changed)):
                rows = []
                for value in sequence.tolist():
                    insert_symbol(rows, value)
                shape = [len(row) for row in rows] + [0] * (dimension - len(rows))
                prefix[idx] = np.cumsum(shape)
            difference = prefix[0] - prefix[1]
            assert np.max(np.abs(difference)) <= 1
            assert abs(2 * np.sum(difference[:-1])) <= 2 * (dimension - 1)
            completed += 1
    print(f"{completed} one-letter perturbations obey Greene's prefix and gap bounds.")


def main():
    check_limit_formula()
    check_poissonized()
    check_sampling()
    check_bounded_differences()


if __name__ == "__main__":
    main()
