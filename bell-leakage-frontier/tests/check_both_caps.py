"""Check the simultaneous bit-leakage frontier in the full Choi basis."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import sqrt

import numpy as np

from check_frontier import all_counts, dicke, objective, require


def best_single(count, fixed):
    """Optimize the unfixed endpoint mass on the unit interval."""
    if fixed == 0:
        return min(1., count/(count-1)**2)
    if fixed == 1:
        return 0.
    lo, hi = 0., 1.
    for _ in range(60):
        mass = (lo+hi)/2
        if mass in (lo, hi):
            break
        derivative = -(count-1)+sqrt(count)*(
            sqrt((1-fixed)/mass)-sqrt(fixed/(1-mass))
        )
        if derivative > 0:
            lo = mass
        else:
            hi = mass
    return (lo+hi)/2


def raw_objective(count, reference, signal):
    return (2*count-(count-1)*(reference+signal)
            +2*sqrt(count)*(sqrt((1-reference)*signal)
                             +sqrt(reference*(1-signal))))


def endpoint_optimum(count, leakage_zero, leakage_one):
    cap_zero = min(1., count*leakage_zero/(count-1))
    cap_one = min(1., count*leakage_one/(count-1))
    plateau = 1/(count+1)
    if min(cap_zero, cap_one) >= plateau:
        return plateau, plateau
    both = (cap_zero, cap_one)
    zero_active = (cap_zero, min(cap_one, best_single(count, cap_zero)))
    one_active = (min(cap_zero, best_single(count, cap_one)), cap_one)
    return max((both, zero_active, one_active),
               key=lambda pair: raw_objective(count, *pair))


def dual_parameters(count, r, s):
    """Dual norm constants and multipliers, allowing projective zero-cap limits."""
    d = count-1
    if r == 0 and s == 0:
        return float(count), float(count), np.inf, np.inf
    if s == 0:
        b, a, lam_one, lam_zero = dual_parameters(count, s, r)
        return a, b, lam_zero, lam_one
    if r == 0:
        u0 = sqrt(count*s)
        v0 = count/u0
        vh = max(0., v0-d) if s == 1 else 0.
        return count+u0, count+vh, np.inf, (v0-vh)/d-1
    u0 = sqrt(count*s/(1-r))
    uh = sqrt(count*(1-s)/r)
    v0, vh = count/u0, count/uh
    return count+u0, count+vh, (uh-u0)/d-1, (v0-vh)/d-1


def verify(count, leakage_zero, leakage_one):
    r, s = endpoint_optimum(count, leakage_zero, leakage_one)
    a, b, lam_zero, lam_one = dual_parameters(count, r, s)
    require(lam_zero >= -2e-12 and lam_one >= -2e-12,
            "Computed candidate fails dual nonnegativity")
    size = 2**count
    choi = np.zeros((2*size, 2*size))
    for sector, p0, p1 in ((0, 1-r, s), (count-1, r, 1-s)):
        vector = np.r_[sqrt(p0)*dicke(count, sector), sqrt(p1)*dicke(count, sector+1)]
        choi += np.outer(vector, vector)
    input_marginal = np.trace(choi.reshape(2, size, 2, size), axis1=1, axis2=3)
    require(np.allclose(input_marginal, np.eye(2), atol=2e-14),
            "The Choi matrix does not preserve the input trace")
    diagonals = np.diag(choi).reshape(2, size)
    for site in range(count):
        zero, one = (np.nonzero((np.arange(size) >> site) % 2 == bit)[0]
                     for bit in (0, 1))
        require(sum(diagonals[0, one]) <= leakage_zero+2e-14,
                "Logical zero exceeds its leakage cap")
        require(sum(diagonals[1, zero]) <= leakage_one+2e-14,
                "Logical one exceeds its leakage cap")
    target = objective(count)
    raw_score = np.sum(choi*target)
    require(abs(raw_score-raw_objective(count, r, s)) < 3e-13,
            "Choi score disagrees with scalar score")

    all_indices = np.arange(size)
    counts = all_counts(count)
    k0, k1, dual_value = all_indices, all_indices+size, a+b
    if np.isfinite(lam_zero):
        dual_zero = a+lam_zero*counts
        dual_value += lam_zero*count*leakage_zero
    else:
        k0, dual_zero = [0], [a]
    if np.isfinite(lam_one):
        dual_one = b+lam_one*(count-counts)
        dual_value += lam_one*count*leakage_one
    else:
        k1, dual_one = [2*size-1], [b]
    indices = np.r_[k0, k1]
    dual_slack = np.diag(np.r_[dual_zero, dual_one])-target[np.ix_(indices, indices)]
    scale = np.sqrt(np.maximum(np.diag(dual_slack), 1e-12))
    require(np.linalg.eigvalsh(dual_slack/np.outer(scale, scale))[0] >= -2e-10,
            "Full-basis dual slack is not positive semidefinite")
    require(abs(raw_score-dual_value) < 2e-10,
            "Full-basis primal and dual objective values differ")
    active = (lam_zero > 1e-8, lam_one > 1e-8)
    return raw_score/(4*count), active


def main():
    cases = 0
    regimes = {"both caps": 0, "zero cap only": 0, "one cap only": 0, "neither cap": 0}
    labels = {(True, True): "both caps", (True, False): "zero cap only",
              (False, True): "one cap only", (False, False): "neither cap"}
    for k in range(2, 8):
        cap = (k-1)/(k*(k+1))
        caps = np.asarray((0., 1e-5, .05, .3, .6, .99, 1., 1.2, 2., 12.))*cap
        for zero in caps:
            for one in caps:
                fidelity, active = verify(k, min(1., zero), min(1., one))
                require(fidelity >= .5-1e-14, "Repetition construction is feasible")
                regimes[labels[active]] += 1
                cases += 1
    for name, checked in regimes.items():
        require(checked > 0, f"Unverified cap regime: {name}")
        print(f"{name}: {checked} checks passed")
    print(f"{cases} full-basis two-cap primal/dual certificates passed")
    print(f"k=4, caps (.05,.05): Bell fidelity {verify(4,.05,.05)[0]:.9f}")


if __name__ == "__main__":
    main()
