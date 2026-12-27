"""Check the odd-cycle profile estimate and sample the critical window."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import pi, sqrt

import numpy as np
from scipy.optimize import minimize


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def path_amplitudes(n):
    m = (n-1)//2
    i = np.arange(n)
    squared = np.where(i % 2, (m-i//2)/(m+1), (i//2)/m)
    return np.sqrt(squared), np.sqrt(1-squared)


def check_profile(a, b):
    n = len(a)
    next_a = np.roll(a, -1)
    s = b+next_a
    g = b-next_a
    baseline_loss = g@g
    l = baseline_loss*(2*n-baseline_loss)
    signs = (-1.)**np.arange(n)
    x = signs*(2*b*b-1)
    start = int(np.argmax(abs(x)))
    extended = np.r_[x, -x][start:start+n+1]
    shaped = extended if extended[0] >= 0 else -extended
    amax = shaped[0]
    require(l+2e-12 >= amax**2, "Antiperiodic amplitude bound failed")
    r = np.roll(s**2, -start)
    rsum = r.sum()
    prefix = np.r_[0, np.cumsum(r)]/rsum
    nominal = amax*(1-2*prefix)
    slack = max(0, l-amax**2)
    error = np.max(abs(shaped-nominal))
    require(error <= sqrt(slack)+4e-11,
            "Centered antiperiodic profile bound failed")

    indices = np.arange(n)
    wrapped = np.r_[x, -x[0]]
    denom = 2+signs*(wrapped[indices]+wrapped[indices+1])-g*g
    require(np.max(abs(s*s-denom)) < 3e-12,
            "Alternating weights do not telescope")


def profile_tests():
    rng = np.random.default_rng(5819)
    count = 0
    for n in (3, 5, 11, 21, 51, 101, 301, 1001):
        path, _ = path_amplitudes(n)
        for _ in range(75):
            theta = rng.uniform(0, pi/2, n)
            check_profile(np.cos(theta), np.sin(theta))
            theta = np.clip(np.arccos(path)+rng.normal(scale=0.1/n,size=n),
                            0, pi/2)
            check_profile(np.cos(theta), np.sin(theta))
            count += 2
    print(f"{count} antiperiodic profile and telescoping checks passed")


def reference_deficits(n, parameter):
    half_angle = pi/(2*n)
    perturbation = parameter*np.sin(half_angle)**2
    uniform = n*n*perturbation/(1+sqrt(1-perturbation))
    path = 1/(1+sqrt(1-1/(n*n)))
    return uniform, path


def critical_expansion_tests():
    betas = (-.25, 0., 1/3, .75, 1.5)
    for n in (101, 301, 1001):
        crossing = 1/(n*n*np.sin(pi/(2*n))**2)
        uniform, path = reference_deficits(n, crossing)
        require(abs(uniform-path) < 1e-13, "Finite crossing does not tie")
        difference = n*n*(crossing-4/pi**2)
        require(abs(difference-1/3) < 1e-4, "Crossing coefficient does not converge")
        for beta in betas:
            uniform, path = reference_deficits(n, 4/pi**2+beta/(n*n))
            actual = n*n*(min(uniform, path)-.5)
            expected = min(1/8, 1/8 + pi**2*(beta-1/3)/8)
            require(abs(actual-expected) < 20/n**2+2e-9,
                    "Critical window coefficient did not converge")
        print(f"n={n} scaled transition shift={difference:.10f}")


def deficit_and_gradient(point, parameter, n):
    theta, phi = point[:n], point[n:]
    a, b = np.cos(theta),np.sin(theta)
    next_a = np.roll(a,-1)
    f = b-next_a
    sine = np.sin(phi)
    w = np.sqrt(1-parameter*sine**2)
    loss_weight = 2*parameter*sine**2/(1+w)
    loss = f@f+loss_weight@(b*next_a)
    dtheta = 2*f*a+2*np.roll(f,1)*b+loss_weight*a*next_a-np.roll(loss_weight*b,1)*b
    dphi = 2*parameter*sine*np.cos(phi)*b*next_a / w
    return n*loss, n*np.r_[dtheta,dphi]


def search_tests():
    rng = np.random.default_rng(7731)
    launches = converged = 0
    largest_gain = 0.
    for n in (5, 7, 9, 13, 21, 31):
        starts_phi = np.r_[np.zeros(n-1),pi/2]
        starts_path = np.arccos(path_amplitudes(n)[0])
        seeds_uniform = np.r_[np.full(n,pi/4),np.full(n,pi/(2*n))]
        seeds_path = np.r_[starts_path, starts_phi]
        for beta in (-.25, 1/3, .75):
            parameter = 4/pi**2+beta/(n*n)
            expected = min(reference_deficits(n,parameter))
            seeds = [seeds_uniform, seeds_path]
            for _ in range(6):
                perturbation = rng.normal(0,.06,n)
                theta = np.clip(starts_path+perturbation,0,pi/2)
                phi = (0.85*starts_phi+
                       0.15*rng.dirichlet(np.ones(n))*pi/2)
                seeds.append(np.r_[theta,phi])
                theta = np.clip(np.full(n,pi/4)+perturbation,0,pi/2)
                phi = rng.dirichlet(np.ones(n)*4)*pi/2
                seeds.append(np.r_[theta,phi])
            for seed in seeds:
                trial = minimize(deficit_and_gradient, seed,
                                 args=(parameter,n), jac=True,
                                 method="SLSQP", bounds=[(0,pi/2)]*(2*n),
                                 constraints={"type":"eq",
                                              "fun":lambda x: sum(x[n:])-pi/2,
                                              "jac":lambda x: np.r_[np.zeros(n), np.ones(n)]},
                                 options={"ftol":2e-13, "maxiter":350})
                launches += 1
                if trial.success:
                    converged += 1
                    require(abs(trial.x[n:].sum()-pi/2) < 2e-10,
                            "Numerical optimizer did not close")
                    largest_gain = max(largest_gain, expected-trial.fun)
    require(largest_gain < 3e-8,
            "A tested construction improved the endpoint envelope")
    print(f"{converged}/{launches} local critical-window searches converged")
    print("No converged search improved the endpoint envelope by 3e-8 in scaled deficit")
    print("These searches illustrate the formulas. They are not global certificates.")


if __name__ == "__main__":
    profile_tests()
    critical_expansion_tests()
    search_tests()
