"""Compare finite pair-graph primal and dual scores on small synthetic instances."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import pi, sin, sqrt

import numpy as np
from scipy.optimize import minimize

from check_cycle import require


def fixed_phase(sites, edges, weights, p, phases):
    """Numerically bracket a fixed-phase score with feasible block solutions."""
    q = 1-p
    design = np.zeros((len(edges), sites, 4))
    for e, (i, j) in enumerate(edges):
        for site, sign in ((i, 1), (j, -1)):
            omega = phases[e]
            design[e, site] = q, p, 2*sign*sqrt(p*q)*omega.real, 2*sign*sqrt(p*q)*omega.imag
    flat = design.reshape(len(edges), 4*sites)
    trace = np.tile([1., 1., 0., 0.], sites)

    def objective(state):
        rows = np.maximum(flat@state, 1e-24)
        return -weights @ np.sqrt(rows), -(weights/(2*np.sqrt(rows))) @ flat

    def determinants(state):
        x, y, a, b = state.reshape(sites, 4).T
        return x*y-a*a-b*b

    trials = minimize(objective, np.tile([1/(2*sites), 1/(2*sites), 0., 0.], sites),
                      jac=True, method="SLSQP",
                      constraints=[{"type": "eq", "fun": lambda x: trace@x-1,
                                    "jac": lambda x: trace},
                                   {"type": "ineq", "fun": determinants}],
                      bounds=[(0., 1.), (0., 1.), (-.5,.5), (-.5,.5)]*sites,
                      options={"ftol": 3e-13, "maxiter": 450})
    repaired = []
    for x, y, a, b in trials.x.reshape(sites, 4):
        value, basis = np.linalg.eigh([[x, a+1j*b], [a-1j*b, y]])
        fixed = (basis*np.maximum(value, 0.))@basis.conj().T
        t = np.trace(fixed).real
        z = fixed[0, 1]
        plus = (t+sqrt(max(0., t*t-4*abs(z)**2)))/2
        repaired.extend([plus, t-plus, z.real, z.imag])
    repaired = np.array(repaired)
    repaired /= trace@repaired
    lower = -objective(repaired)[0]

    def eigenvalues(k):
        x, y, a, b = np.tensordot(k, design, axes=1).T
        return (x+y+np.sqrt((x-y)**2+a*a+b*b))/2

    def dual(k):
        return sum(weights**2/k), -weights**2/k**2

    trial = minimize(dual, np.full(len(edges), 1/(2*len(edges))),
                     jac=True, method="SLSQP", bounds=[(1e-8, 1.)]*len(edges),
                     constraints=[{"type": "ineq", "fun": lambda k: 1-eigenvalues(k)}],
                     options={"ftol": 3e-13, "maxiter": 450})
    safe = trial.x/(max(1., eigenvalues(trial.x).max())+2e-13)
    upper = sqrt(dual(safe)[0])
    if upper-lower > 8e-7:
        maps = np.zeros((len(edges), 2, 2*sites), complex)
        for e, edge in enumerate(edges):
            for index, site in enumerate(edge):
                sign = 1-2*index
                maps[e, index, 2*site:2*site+2] = sqrt(q), sign*sqrt(p)*phases[e]

        def raw(point):
            xi = point[:2*sites]+1j*point[2*sites:]
            output = maps@xi
            norms = np.maximum(np.linalg.norm(output, axis=1), 1e-24)
            factors = output* (weights/norms)[:,None]
            gradient = np.einsum("eij,ei->j", maps.conj(), factors)
            return -weights@norms, -np.r_[gradient.real,gradient.imag]

        rng = np.random.default_rng(116)
        for start in rng.normal(size=(8, 4*sites)):
            search = minimize(raw, start/np.linalg.norm(start), jac=True, method="SLSQP",
                              constraints={"type": "eq", "fun": lambda x: x@x-1,
                                           "jac": lambda x: 2*x},
                              options={"ftol": 1e-14, "maxiter": 550})
            lower = max(lower, -raw(search.x/np.linalg.norm(search.x))[0])
            if upper-lower < 8e-7:
                break
    require(-1e-10 <= upper-lower < 8e-7, f"Fixed-phase bracket {lower} {upper}, p={p}, primal {trials.message}, dual {trial.message}")
    return lower, upper


def check_blocks():
    rng = np.random.default_rng(7714)
    triangle = [(0,1), (1,2), (2,0)]
    low, high = fixed_phase(3, triangle, np.full(3, 1/3), .5, np.array([-1.,1.,1.]))
    exact = (1+sqrt(2))/3
    require(low <= exact+1e-10 and high >= exact-1e-10,
            "Balanced triangle missed its exact value")
    cases = [
        (3, triangle),
        (4, [(0,1),(1,2),(2,3),(3,0),(0,2)]),
        (5, [(0,1),(1,2),(2,0),(3,4)]),
        (5, [(0,1),(1,2),(2,3),(3,4),(4,0),(1,3)]),
    ]
    for sites, edges in cases:
        for p in (.02, .23, .5):
            w = rng.uniform(.1, 1., len(edges))
            w /= w.sum()
            phases = np.exp(1j*rng.uniform(-pi, pi, len(edges)))
            fixed_phase(sites, edges, w, p, phases)
    print("13 fixed-phase primal-dual brackets passed, including the balanced triangle")


def check_rounding():
    rng = np.random.default_rng(20261226)
    for _ in range(120):
        v = rng.normal(size=(2, 6)) + 1j*rng.normal(size=(2, 6))
        a, b = v/np.linalg.norm(v)
        p = rng.uniform(0., .5)
        mass = (1-p)*abs(a)**2+p*abs(b)**2
        z = sqrt(p*(1-p))*a*b
        i, j = np.triu_indices(len(a), 1)
        steps = int(rng.integers(2, 100))
        phase = np.angle(z[i]-z[j])
        rounded = np.rint(phase*steps/(2*pi))*2*pi/steps
        full = mass[i]+mass[j]+2*abs(z[i]-z[j])
        actual = mass[i]+mass[j]+2*np.real(np.exp(-1j*rounded)*(z[i]-z[j]))
        factor = np.cos(pi/(2*steps))**2
        require(np.all(actual+1e-14 >= full*factor), "Rounding factor failed")
    print("120 grid rounding comparisons passed")


def check_tensor_constructions():
    count = 0
    for n in (3, 5, 7, 9):
        j = np.arange(n)
        labels = np.arange(2**n).reshape([2]*n)
        cuts = [np.moveaxis(labels, (i, (i+1)%n), (0, 1)).reshape(4, -1)
                for i in range(n)]
        for p, path in ((.0001, False), (.5, True), (.35, True)):
            anchor = np.zeros(2**n)
            anchor[0], anchor[-1] = sqrt(1-p), sqrt(p)
            if path:
                m = n//2
                left_square = np.where(j%2, (m-j//2)/(m+1), (j//2)/m)
                phases = pi*j
                gain = sqrt(n*n-1)
            else:
                left_square = np.full(n, .5)
                phases = 2*pi*(n//2)*j/n
                gain = n*sqrt(1-4*p*(1-p)*sin(pi/(2*n))**2)
            coefficient = 1-p-p*np.exp(-1j*(np.roll(phases,-1)-phases))
            left = np.sqrt(left_square)
            right = np.sqrt(1-left_square)*np.exp(1j*np.angle(coefficient))
            response = np.zeros(2**n, complex)
            for i, cut in enumerate(cuts):
                local = np.zeros((4,4), complex)
                local[[2,1],0] = [left[i],right[i]]
                local[[2,1],3] = np.exp(1j*phases[i])*np.array(
                     [-right[i].conjugate(),left[i].conjugate()])
                response[cut] += local@anchor[cut]
            norm = np.linalg.norm(response)
            require(abs(norm**2-n-gain) < 1e-11, "Encoder response norm mismatch")
            signal = response/norm
            scores = []
            for cut in cuts:
                cross = anchor[cut]@signal[cut].conj().T
                scores.append(np.linalg.svd(cross[:, 1:3], compute_uv=False).sum())
            require(abs(np.mean(scores)-norm/n) < 1e-12, "SVD score mismatch")
            count += 1
    print(f"{count} uniform and path encoders matched direct partial traces")


if __name__ == "__main__":
    check_blocks()
    check_rounding()
    check_tensor_constructions()
