"""Check the finite path regime for the odd-ring coherence reduction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import pi, sin, sqrt

import numpy as np
from scipy.optimize import minimize


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def value_and_gradient(point, contrast, sites):
    angles, departures = point[:sites], point[sites:]
    left, right = np.cos(angles), np.sin(angles)
    following = np.roll(left, -1)
    weights = np.sqrt((1-contrast)+contrast*np.cos(departures/2)**2)
    derivative = (-np.sin(departures/2)/2 if contrast == 1
                  else -contrast*np.sin(departures)/(4*weights))
    value = 2*np.dot(weights*right, following)
    angle_gradient = 2*(weights*left*following-np.roll(weights*right, 1)*right)
    departure_gradient = 2*derivative*right*following
    return -value, -np.r_[angle_gradient, departure_gradient]


def path(sites):
    half = sites//2
    masses = np.zeros(sites)
    masses[::2] = np.arange(half+1)/half
    masses[1::2] = np.arange(half, 0, -1)/(half+1)
    departures = np.zeros(sites)
    departures[-1] = pi
    return np.r_[np.arccos(np.sqrt(masses)), departures]


def threshold(sites):
    return 2/(sqrt(sites*sites-1)*sin(pi/sqrt(2*sites))**2)


def check_analytical_ingredients():
    rng = np.random.default_rng(2562)
    near = 0
    count = 0
    for sites in (3, 5, 7, 11, 23, 101):
        sine_sum = sites*sin(pi/(2*sites))**2
        for index in range(240):
            if index % 3 == 0:
                angle = rng.uniform(0, pi/2, sites)
            elif index % 3 == 1:
                angle = pi/4 + .4*rng.normal(size=sites)/sites
            else:
                angle = np.arccos(np.sqrt(.5+.4*np.cos(
                    2*pi*(sites//2)*np.arange(sites)/sites+rng.uniform(0,2*pi))))
            angle = np.clip(angle, 0, pi/2)
            left, right = np.cos(angle), np.sin(angle)
            factors = 2*right*np.roll(left, -1)
            baseline = sum(factors)
            loss = (sites-baseline)*(sites+baseline)
            require(max(abs(2*left**2-1))**2 <= loss+3e-12,
                    "Odd alternating bound failed")
            if loss < 1:
                require(sum(1/factors) <= baseline/(1-loss)+3e-10,
                        "Refined harmonic bound failed")
                near += 1
            delta = pi*rng.dirichlet(np.full(sites, .15 if index%2 else 4.))
            require(sum(np.sin(delta/2)**2) >= sine_sum-3e-14,
                    "Uniform sine-squared bound failed")
            contrast = threshold(sites) + rng.random()*(1-threshold(sites))
            actual = -value_and_gradient(np.r_[angle,delta], contrast, sites)[0]
            require(actual <= sqrt(sites*sites-1)+3e-12,
                    "Finite path bound failed")
            count += 1
    print(f"{count} alternating, angular and path-bound checks passed")
    print(f"{near} configurations with small baseline loss met the harmonic bound")


def check_numerical_search():
    rng = np.random.default_rng(10266)
    searches = 0
    converged = 0
    largest_excess = -float("inf")
    for sites in (3, 5, 7, 11, 17):
        target = sqrt(sites*sites-1)
        trial_path = path(sites)
        variable_sum = np.r_[np.zeros(sites), np.ones(sites)]
        constraint = {"type": "eq", "fun": lambda z: variable_sum@z-pi,
                      "jac": lambda z: variable_sum}
        bounds = [(0,pi/2)]*sites+[(0,pi)]*sites
        for contrast in (threshold(sites), .5*(1+threshold(sites)), 1.):
            require(abs(-value_and_gradient(trial_path, contrast, sites)[0]-target) < 2e-13,
                    "Path did not attain its claimed gain")
            for i in range(8):
                angles = rng.uniform(0,pi/2,sites)
                departures = pi*rng.dirichlet(np.ones(sites))
                trial = minimize(value_and_gradient, np.r_[angles,departures],
                                 args=(contrast, sites), jac=True, method="SLSQP",
                                 bounds=bounds, constraints=constraint,
                                 options={"ftol":1e-13,"maxiter":320})
                searches += 1
                if trial.success:
                    require(-trial.fun <= target+3e-10, "Search beat the path bound")
                    converged += 1
                    largest_excess = max(largest_excess, -trial.fun-target)
    print(f"{converged}/{searches} local searches converged without exceeding the path")
    print(f"Largest numerical excess over path {largest_excess:+.3e}")


def display_limit():
    for sites in (11, 101, 1001):
        for contrast in (.25, .75):
            uniform_loss = sites*sites*contrast*sin(pi/(2*sites))**2/(
                1+sqrt(1-contrast*sin(pi/(2*sites))**2))
            path_loss = 1/(1+sqrt(1-1/sites**2))
            limit = min(contrast*pi*pi/8, .5)
            print(f"sites={sites} contrast={contrast:.2f} scaled witness deficit "
                  f"{min(uniform_loss,path_loss):.10f} limit={limit:.10f}")


if __name__ == "__main__":
    check_analytical_ingredients()
    check_numerical_search()
    display_limit()
