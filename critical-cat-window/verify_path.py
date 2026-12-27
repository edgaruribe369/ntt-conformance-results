"""Check near-path inequalities and compare seeded critical-region trials."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import pi, sin, sqrt

import numpy as np
from scipy.optimize import minimize


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def path_mass(sites):
    half = sites // 2
    mass = np.empty(sites)
    mass[::2] = np.arange(half + 1) / half
    mass[1::2] = np.arange(half, 0, -1) / (half + 1)
    return mass


def check_near_path():
    rng = np.random.default_rng(475125)
    epsilon_min = 0.25
    cutoff = epsilon_min / 16
    count = 0
    for sites in (513, 1025, 2049, 8193):
        for _ in range(64):
            amplitude = 1 - rng.uniform(0.001, 0.49) * cutoff**2 / 16
            # The exact path has equal incidence magnitudes at its zero bond.
            # Scale its staggered profile while keeping that equality.
            masses = (1 + amplitude * (2 * path_mass(sites) - 1)) / 2
            left, right = np.sqrt(masses), np.sqrt(1 - masses)
            follow = np.roll(left, -1)
            gradient = float(np.dot(right - follow, right - follow))
            path_loss = 1 / (sites + sqrt(sites * sites - 1))
            require(gradient < path_loss, "Trial misses the low-gradient regime")
            x = (-1.0)**np.arange(sites) * (2 * right**2 - 1)
            # This construction starts at its largest positive staggered value.
            require(np.argmax(abs(x)) in (0, sites - 1),
                    "Expected maximal endpoint")
            a = max(abs(x))
            d = 1 - a*a
            resistance = (right + follow)**2
            ratios = np.r_[0, np.cumsum(resistance[:-1])] / resistance.sum()
            slack = max(0., gradient * (2 * sites - gradient) - a*a)
            require(np.max(abs(x - a*(1-2*ratios))) < 2*sqrt(slack)+3e-10,
                    "Resistance ramp bound failed")
            require(np.max(abs(x - a*(1-2*np.arange(sites)/sites)))
                    < 2*sqrt(d)+4/sites+1e-12, "Uniform ramp bound failed")
            require(d*np.mean(1/(1-x*x)) < epsilon_min/2,
                    "Near-path reciprocal estimate failed")
            departure = np.zeros(sites)
            departure[-1] = pi/2
            epsilon = rng.uniform(epsilon_min, .6)
            w = np.sqrt(1-epsilon*np.sin(departure)**2)
            deficit = gradient + 2*np.dot(right*follow, 1-w)
            require(deficit > path_loss, "Trial unexpectedly improved the path")
            count += 1
    print(f"{count} near-path trials verified the resistance and reciprocal estimates")


def negative_gain(point, contrast, sites):
    angle, departures = point[:sites], point[sites:]
    left, right = np.cos(angle), np.sin(angle)
    next_left = np.roll(left, -1)
    w = np.sqrt(1-contrast*np.sin(departures/2)**2)
    w_prime = -contrast*np.sin(departures)/(4*w)
    value = 2*np.dot(w*right, next_left)
    angular = 2*(w*left*next_left-np.roll(w*right, 1)*right)
    phase = 2*w_prime*right*next_left
    return -value, -np.r_[angular, phase]


def check_critical_search():
    rng = np.random.default_rng(7241)
    attempted = converged = 0
    excess = {}
    for sites in (3, 5, 7, 13, 25, 51):
        switch = 1 / (sites*sin(pi/(2*sites)))**2
        trial_path = np.r_[np.arccos(np.sqrt(path_mass(sites))),
                           np.zeros(sites-1), pi]
        trial_uniform = np.r_[np.full(sites, pi/4), np.full(sites, pi/sites)]
        phase_sum = np.r_[np.zeros(sites), np.ones(sites)]
        constraint = {"type": "eq", "fun": lambda v: phase_sum@v-pi,
                      "jac": lambda v: phase_sum}
        bounds = [(0,pi/2)]*sites+[(0,pi)]*sites
        for contrast in (switch*.97, switch, switch*1.03):
            target = max(sites*sqrt(1-contrast*sin(pi/(2*sites))**2),
                         sqrt(sites*sites-1))
            for initial in (trial_path, trial_uniform,
                            np.r_[rng.uniform(0,pi/2,sites),
                                  pi*rng.dirichlet(np.ones(sites))]):
                trial = minimize(negative_gain, initial,
                                 args=(contrast, sites), jac=True, method="SLSQP",
                                 constraints=constraint, bounds=bounds,
                                 options={"ftol": 2e-13, "maxiter": 350})
                attempted += 1
                if trial.success:
                    if -trial.fun > target+2e-10:
                        excess[sites] = max(excess.get(sites, 0), -trial.fun-target)
                    converged += 1
    print(f"{converged}/{attempted} critical-region searches converged")
    print("Numerical excesses by cycle size", {n: round(float(delta), 9) for n, delta in excess.items()})


def check_triangle_counterexample():
    # At contrast 4/9 both branches have squared gain 8. With squared
    # left amplitudes (1/10, 1/2, 9/10), the first two bonds contribute
    # 3/sqrt(5) each and the last contributes sqrt(5)/15.
    trial_gain_squared = 5 * (Fraction(6, 5) + Fraction(1, 15))**2
    switching_gain_squared = 9 * (1 - Fraction(4, 9) * Fraction(1, 4))
    require(trial_gain_squared - switching_gain_squared == Fraction(1, 45),
            "Triangle counterexample is not exact")
    print("Exact triangle excess in squared gain is 1/45")


def check_concentrated_branch():
    checked = 0
    for half in (1, 2, 3, 8, 25):
        sites = 2 * half + 1
        transition = Fraction(1, half + 1)
        for contrast in (Fraction(0), transition / 4, transition / 2, transition):
            weight_square = 1 - contrast
            step = contrast / weight_square
            masses = [Fraction(0)] * sites
            for j in range(half + 1):
                masses[2*j] = Fraction(1, 2) + (j - Fraction(half, 2)) * step
            for j in range(half):
                masses[2*j+1] = weight_square * (1 - masses[2*j])
            require(all(0 <= value <= 1 for value in masses),
                    "Concentrated branch magnitudes are infeasible")
            for i in range(sites):
                ratio_squared = (weight_square if i % 2 == 0 else 1 / weight_square)
                if i == sites - 1:
                    ratio_squared = 1
                require(masses[(i+1) % sites] == ratio_squared * (1 - masses[i]),
                        "A concentrated branch dual inequality is not tight")
            if contrast == transition:
                gain_squared = ((half+1) * weight_square + half)**2 / weight_square
                require(gain_squared == sites*sites - 1,
                        "Concentrated branch does not connect to the path value")
            checked += 1
    print(f"{checked} exact rational checks of the single-angle branch")


if __name__ == "__main__":
    check_near_path()
    check_critical_search()
    check_triangle_counterexample()
    check_concentrated_branch()
