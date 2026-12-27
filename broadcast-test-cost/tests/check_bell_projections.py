"""Independent checks of information projections onto signed broadcast facets."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import norm


@lru_cache(maxsize=None)
def occupations(total, length, low=1):
    """Enumerate sorted positive compositions of total."""
    if length == 1:
        return ((total,),) if total >= low else ()
    return tuple(
        (value, *tail)
        for value in range(low, total // length + 1)
        for tail in occupations(total - value, length - 1, value)
    )


def signed_score(d, depth):
    """Return score on three Bell masses and the analytic crossover support."""
    mu = 2 - 2 * (d - 2) / (depth - 1)
    slope = mu / d
    score = np.array((slope - 1, slope, 0.0))
    bound = mu * (depth + 1) / (2 * d * depth)
    return mu, score, bound


def supporting_block(counts, mu):
    n = np.asarray(counts, dtype=float)
    root = np.sqrt(n)
    values, vectors = np.linalg.eigh(mu * np.diag(n) - np.outer(root, root))
    return values[-1], np.dot(n, vectors[:, -1] ** 2)


def population_interval(d, depth, mu):
    total_pair = depth + 1
    pair = ((total_pair + 1) // 2, total_pair // 2) + (1,) * (d - 2)
    extreme = (depth,) + (1,) * (d - 1)
    return np.sort([supporting_block(profile, mu)[1] / depth for profile in (pair, extreme)])


def bell_coordinates(population, score, bound):
    fidelity = score[1] * population - bound
    return np.array((fidelity, population - fidelity, 1 - population))


def projected_by_power(target, score, bound, order):
    """Chernoff coefficient maximizer for p^order q^(1-order).

    At order 1 the same normal constraint gives forward KL projection.
    """
    centered = score - bound
    pole = min(-1 / centered[centered < 0])

    def weights(tilt):
        log_values = np.log(target) - np.log1p(tilt * centered) / order
        return np.exp(log_values - max(log_values))

    tilt = brentq(
        lambda t: centered @ weights(t), 0.0, pole * (1 - 1e-12),
        xtol=1e-16, rtol=1e-14,
    )
    raw = weights(tilt)
    return raw / raw.sum(), tilt


def projected_reverse(target, score, bound):
    centered = score - bound
    tilt = brentq(
        lambda t: centered @ (target * np.exp(-t * centered)), 0.0, 2.0,
        xtol=1e-16, rtol=1e-14,
    )
    q = target * np.exp(-tilt * centered)
    return q / q.sum()


def log_minus_linear(x):
    """Compute log1p(x)-x without cancellation near zero."""
    series = x*x*(-0.5 + x*(1/3 + x*(-0.25 + x/5)))
    return np.where(np.abs(x) < 1e-4, series, np.log1p(x) - x)


def kl(p, q):
    return -p @ log_minus_linear((q-p)/p)


def chernoff_order(p, q, order):
    delta = (q-p)/p
    power = 1 - order
    stable = delta**2 * power * (power-1) * (
        0.5 + delta*(power-2)*(1/6 + delta*(power-3)/24)
    )
    ordinary = np.expm1(power*np.log1p(delta)) - power*delta
    power_residual = np.where(np.abs(delta) < 1e-4, stable, ordinary)
    return -np.log1p(p @ power_residual)


def chernoff_saddle(target, score, bound, margin):
    def objective(order):
        comparison, _ = projected_by_power(target, score, bound, order)
        return -chernoff_order(target, comparison, order)/margin**2

    result = minimize_scalar(objective, bounds=(0.01, 0.99), method="bounded",
                             options={"xatol": 1e-8})
    tilt_order = result.x
    comparison, _ = projected_by_power(target, score, bound, tilt_order)
    assert 0.46 < tilt_order < 0.54
    return comparison, tilt_order, -result.fun*margin**2


def verify_case(d, k, j, population=None):
    ell = k + j
    mu, score, bound = signed_score(d, ell)
    endpoint = population is None
    if endpoint:
        eigenvalue, count = supporting_block((k,) + (1,) * (d - 1), mu)
        population = count/k
        target_score, target_support = score, eigenvalue/(d*k)
        tail_limit = 1.0
    else:
        mu0, target_score, target_support = signed_score(d, k)
        left, right = population_interval(d, k, mu0)
        assert left < population < right
        tail_limit = population
    p = bell_coordinates(population, target_score, target_support)
    gap = score @ p - bound
    assert min(p) > 0 and gap > 0

    slope = mu if endpoint else mu0
    for depth, direction, cap in ((k, slope, target_support), (ell, mu, bound)):
        if depth <= 48:
            raw = max(
                supporting_block(row, direction)[0]
                for row in occupations(depth+d-1, d)
            )
            assert abs(raw/(d*depth)-cap) < 2e-13

    q, tilt = projected_by_power(p, score, bound, 1.0)
    q_reverse = projected_reverse(p, score, bound)
    q_chernoff, order, chernoff = chernoff_saddle(p, score, bound, gap)
    left, right = population_interval(d, ell, mu)
    for comparator in (q, q_reverse, q_chernoff):
        assert left < comparator[:2].sum() < right
        assert abs(score @ comparator - bound) < 2e-14

    # Independently minimize over the full exposed face.
    def minimize_on_face(objective):
        return minimize_scalar(
            lambda x: objective(bell_coordinates(population+x, score, bound))/gap**2,
            bounds=(left-population+1e-10, right-population-1e-10), method="bounded",
            options={"xatol": 1e-13}
        )

    if k <= 400:
        for rhs, objective in (
            (kl(p, q), lambda r: kl(p, r)),
            (kl(q_reverse, p), lambda r: kl(r, p)),
            (chernoff, lambda r: chernoff_order(p, r, order)),
        ):
            opt = minimize_on_face(objective)
            assert abs(opt.fun*gap**2-rhs) < max(1e-18, rhs*2e-5), (d,k,j,population,opt.fun*gap**2,rhs)

    # Verify exact one-observation likelihood-ratio support certificates.
    assert np.max(abs(p/q - (1 + tilt*(score-bound)))) < 1e-13
    product = (p/q_chernoff)**order
    gradient = (product-product[2])[:2]
    slope_kkt = np.dot(gradient, score[:2])/np.dot(score[:2], score[:2])
    assert np.max(abs(gradient - slope_kkt*score[:2])) < 1e-13 and slope_kkt > 0
    a_inf = np.array((2/d-1, 2/d, 0))
    p_inf = bell_coordinates(tail_limit, a_inf, 1/d)
    variance = p_inf @ (a_inf - p_inf @ a_inf)**2
    return p, q, q_reverse, q_chernoff, gap, kl(p,q), kl(q_reverse,p), chernoff, order, variance


def validate_endpoints():
    passed = 0
    for d in range(3, 9):
        for k in (35, 100, 400, 1000, 8000):
            for j in (1, 3, min(k, 12)):
                values = verify_case(d, k, j)
                *_, gap, forward, reverse, chernoff, _, variance = values
                if k == 8000:
                    step = 1/k - 1/(k+j)
                    predicted_gap = (d-1)*step/d
                    assert abs(gap/predicted_gap-1) < 0.004
                    predicted_forward = (d-1)*step**2/2
                    assert max(abs(forward/predicted_forward-1),
                               abs(reverse/predicted_forward-1),
                               abs(4*chernoff/predicted_forward-1)) < 0.004
                passed += 1
    print(f"{passed} extreme-profile endpoint projections checked")


def main():
    validate_endpoints()
    comparisons = 0
    for d in range(3, 9):
        for k in (35, 100, 400, 1000, 8000):
            for j in (1, 3, min(k, 12)):
                for population in (0.66, 0.75, 0.82):
                    p, q, qr, qc, gap, forward, reverse, c, order, variance = verify_case(
                        d, k, j, population
                    )
                    if k == 8000:
                        expected_gap = (1 + (d-2)*(2*population-1))*j/(d*k*k)
                        assert abs(gap/expected_gap-1) < 0.003
                        assert max(abs(2*variance*forward/gap**2-1),
                                   abs(2*variance*reverse/gap**2-1),
                                   abs(8*variance*c/gap**2-1)) < 0.003
                    comparisons += 1
    p, q, qr, qc, gap, forward, reverse, c, order, variance = verify_case(3,100,1,0.75)
    print(f"{comparisons} projection cases checked; exact enumerations at small depth")
    print(f"Qutrit k=100, ell=101, P=0.75, signed margin={gap:.12g}")
    for name, values in (("source p", p), ("forward projection", q),
                         ("reverse projection", qr), ("Chernoff comparator", qc)):
        print(f"{name}: " + " ".join(f"{v:.12g}" for v in values))
    print(f"Stein forward {forward:.12g} nats/use; reverse {reverse:.12g} nats/use")
    print(f"Chernoff {c:.12g} nats/use at order {order:.9g}")
    gaussian_size = variance*(2*norm.ppf(0.95)/gap)**2
    print(f"Leading Gaussian calibration: {gaussian_size:.6g} uses for risks 0.05 each")
    p, q, qr, qc, gap, forward, reverse, c, order, variance = verify_case(3,100,1)
    print(f"Extreme source k=100, ell=101: P={p[:2].sum():.12g}, margin={gap:.12g}")
    print(f"Endpoint forward {forward:.12g}; reverse {reverse:.12g}; Chernoff {c:.12g} nats/use")
    print(f"Endpoint rare probabilities {p[2]:.12g} (source), {q[2]:.12g} (forward projection)")
    print(f"Endpoint leading Gaussian calibration: {variance*(2*norm.ppf(0.95)/gap)**2:.6g} uses")


if __name__ == "__main__":
    main()
