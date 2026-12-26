"""Depolarizing envelope, checked against direct constrained numerical search."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import math
import numpy as np
from scipy.optimize import brentq, minimize


def saving(z, c):
    """Branch gain on the useful segment."""
    s = math.sqrt(1+3*c*c)
    r = math.sqrt((1-c*c)*(1+z)**2+4*c*c)
    return (s+z-r)/4


def slope(z, c):
    r = math.sqrt((1-c*c)*(1+z)**2+4*c*c)
    return (1-(1-c*c)*(1+z)/r)/4


def optimal_allocation(c, epsilon):
    e = min(epsilon, 0.25)
    def A(z):
        return saving(z, c)-z*slope(z, c)
    def derivative(P):
        return A(e/P)-A(3*e/(1-P))/3
    if not e or c in (0, 1) or e == .25:
        P = .25
    elif derivative(1-3*e) >= 0:
        P = 1-3*e
    else:
        P = brentq(derivative, .25, 1-3*e, xtol=1e-14)
    gain = P*saving(e/P,c)+(1-P)*saving(3*e/(1-P),c)/3
    return gain, P


def direct_gain(P, v, c):
    """Compute error by diagonalizing the two signed output differences."""
    h = (1+math.sqrt(1-c*c))/2
    ket = np.array([math.sqrt(h),0,0,math.sqrt(1-h)])
    pure = np.outer(ket,ket)
    replacement = np.kron(np.eye(2)/2,np.diag([h,1-h]))
    def norm(matrix):
        return abs(np.linalg.eigvalsh(matrix)).sum()/2
    total = 0.
    for mass, beta, shift in ((P,1,-v),(1-P,-1/3,v)):
        delta = mass*beta*(pure-replacement)
        total += norm(delta)-norm(delta-shift*replacement)
    return total


def search(c, budget):
    """Search both signs, all actual laws and feasible transfer sizes."""
    def unpack(x):
        v = budget*x[0]
        P = max(v,0)+(1-abs(v))*x[1]
        return P, v
    def cost(x):
        return -direct_gain(*unpack(x), c)
    # For P in [max(v,0),1+min(v,0)] the source masses are nonnegative.
    starts = [(t, y) for t in np.linspace(-1,1,9) for y in np.linspace(0,1,11)]
    seed = min(starts, key=cost)
    opt = minimize(cost, seed, method="Nelder-Mead", bounds=[(-1,1),(0,1)],
                   options={"xatol":1e-11,"fatol":1e-14,"maxiter":1000})
    return -opt.fun


def main():
    rng = np.random.default_rng(1908)
    for _ in range(256):
        c,z = rng.uniform(.0001,.9999,2)
        d = 1e-6
        diff = (saving(z+d,c)-saving(z-d,c))/(2*d)
        assert abs(slope(z,c)-diff)<1e-9
        derivative = saving(1,c)+slope(z,c)-3*(saving(z,c)-z*slope(z,c))
        assert derivative >= c*c-(math.sqrt(1+3*c*c)-1)/2-2e-14
    print("256 derivative and boundary comparisons passed")
    cases = [(c,eps) for c in (0,.1,.4,.7,.999,1)
             for eps in (0,.01,.15,.23,.25,.7,1)]
    # The simulated mass search includes inactive budgets beyond saturation.
    cases += [(rng.uniform(.05,.95),rng.uniform(.003,.24)) for _ in range(40)]
    for c, eps in cases:
        gain, P = optimal_allocation(c,eps)
        assert abs(gain-direct_gain(P,min(.25,eps),c)) < 1e-12
        value = search(c,eps)
        # Across flat maxima, a direct simplex can stop on a lower kink.
        if gain-value > 1e-8:
            from scipy.optimize import differential_evolution
            def cost(x):
                v = eps*x[0]
                return -direct_gain(max(v,0)+(1-abs(v))*x[1],v,c)
            value = -differential_evolution(cost,[(-1,1),(0,1)],seed=918,
                                            tol=1e-9,atol=1e-11).fun
        assert abs(value-gain)<1e-8, (c,eps,P,gain,value)
    print(len(cases),"direct two-variable transfer searches passed, tolerance 1e-8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    main()
