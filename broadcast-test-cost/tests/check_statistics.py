"""High-precision checks of projected trinomial broadcast calibration."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import mpmath as mp

mp.mp.dps = 70


def signed_extreme(d, k, slope):
    """Scaled occupation eigenvalue and exact score derivative."""
    t = 1 / mp.mpf(k)
    a, b = slope - 1, slope - d + 1
    delta = a - b * t
    root = mp.sqrt(delta * delta + 4 * (d - 1) * t)
    eigenvalue = (a + b * t + root) / 2
    population = (1 + t + delta * (1 - t) / root) / 2
    return eigenvalue, population


def law(d, population, eigenvalue, slope):
    bell = (slope * population - eigenvalue) / d
    return (bell, population - bell, 1 - population)


def moment(weights, values):
    return mp.fdot(weights, values)


def normalized_tilt(p, values, power, parameter):
    def factor(value):
        if power == 0:
            return mp.exp(parameter * value)
        return mp.exp(-mp.log1p(-power * parameter * value) / power)

    unnormalized = [p_i * factor(value) for p_i, value in zip(p, values)]
    z = mp.fsum(unnormalized)
    return tuple(q_i / z for q_i in unnormalized)


def project(p, values, power, threshold, variance):
    gap = threshold - moment(p, values)
    parameter = mp.findroot(
        lambda t: moment(normalized_tilt(p, values, power, t), values) - threshold,
        (gap / variance, 2 * gap / variance),
    )
    return normalized_tilt(p, values, power, parameter)


def kl(left, right):
    return mp.fsum(a * mp.log(a / b) for a, b in zip(left, right))


def affinity(p, q, power):
    return mp.fsum(a**power * b**(1-power) for a, b in zip(p, q))


def case(d, k, ell):
    slope = 2 - 2 * mp.mpf(d - 2) / (ell - 1)
    target_root, target_population = signed_extreme(d, k, slope)
    cutoff_root, cutoff_population = signed_extreme(d, ell, slope)
    assert abs(cutoff_root - slope * (ell + 1) / (2 * ell)) < mp.mpf("1e-65")
    p = law(d, target_population, target_root, slope)
    assert all(p_i > 0 for p_i in p)
    score = (1 - slope / d, -slope / d, mp.mpf(0))
    target_mean = moment(p, score)
    threshold = -cutoff_root / d
    gap = threshold - target_mean
    variance = moment(p, [(v - target_mean)**2 for v in score])
    assert gap > 0
    largest_balanced_population = mp.mpf(ell + 2) / (2 * ell)
    assert largest_balanced_population < target_population < cutoff_population

    same_p = (p[0] + gap, p[1] - gap, p[2])
    assert all(q_i > 0 for q_i in same_p)
    assert abs(moment(same_p, score) - threshold) < mp.mpf("1e-65")
    projections = []
    for power in (0, mp.mpf(1) / 8, mp.mpf(1) / 2, mp.mpf(7) / 8, 1):
        q = project(p, score, power, threshold, variance)
        assert abs(mp.fsum(q) - 1) < mp.mpf("1e-65")
        assert abs(moment(q, score) - threshold) < mp.mpf("1e-65")
        assert largest_balanced_population < q[0] + q[1] < target_population
        assert q[2] > p[2]
        derivatives = [
            mp.log(q_i / p_i) if power == 0 else -(p_i / q_i)**power
            for p_i, q_i in zip(p, q)
        ]
        # KKT equality on the active plane, with a nonnegative multiplier.
        dual_slope = (derivatives[0] - derivatives[1]) / (score[0] - score[1])
        assert dual_slope > 0
        assert abs(derivatives[0] - derivatives[2] - dual_slope * score[0]) < mp.mpf("1e-65")
        if power == 0:
            assert kl(q, p) < kl(same_p, p)
        elif power == 1:
            assert kl(p, q) < kl(p, same_p)
        else:
            assert affinity(p, q, power) > affinity(p, same_p, power)
        projections.append(q)

    time_gap = 1 / mp.mpf(k) - 1 / mp.mpf(ell)
    rough_kl = (d-1) * time_gap**2 / 2
    exact_back = kl(projections[0], p)
    exact_for = kl(p, projections[-1])
    affinity_at_half = -mp.log(affinity(p, projections[2], mp.mpf(1) / 2))
    moderate_ratio = affinity_at_half / (rough_kl / 4)
    return gap, variance, exact_back / rough_kl, exact_for / rough_kl, moderate_ratio


def main():
    n_cases = 0
    largest_residual = mp.mpf(0)
    for d in range(3, 9):
        for k in (100, 1000, 10000):
            for ell in (k + 1, k + 3, 2 * k, k * k):
                gap, variance, reverse, forward, affinity_ratio = case(d, k, ell)
                n_cases += 1
                residual = max(abs(reverse-1), abs(forward-1), abs(affinity_ratio-1))
                largest_residual = max(largest_residual, residual)
                assert residual < mp.mpf(8 * d) / k
                if (d, k, ell) == (3, 100, 101):
                    z = mp.sqrt(2) * mp.erfinv(mp.mpf("0.9"))
                    n_gaussian = variance / gap**2 * (2 * z)**2
                    print("Qutrit 100 to 101, signed mean gap:", mp.nstr(gap, 12))
                    print("Qutrit 100 to 101, signed variance:", mp.nstr(variance, 12))
                    print("Qutrit 100 to 101, Gaussian shot estimate at 5% and 5%:", mp.nstr(n_gaussian, 9))
    print(f"{n_cases} windows, five analytic projections per window")
    print("Worst residual versus leading KL and half-power scales:", mp.nstr(largest_residual, 8))


if __name__ == "__main__":
    main()
