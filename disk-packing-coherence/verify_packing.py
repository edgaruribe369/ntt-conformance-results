"""Check disk-derived cat encodings, pair reductions, and the shell construction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import ceil, floor, log, pi, sin, sqrt
import numpy as np


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def from_geometry(radii, centers, p):
    """Map a signed packing to physical one-excitation and hole coefficients."""
    q = 1-p
    scaled_mass = 1-radii
    inner = np.sqrt(np.maximum(0, scaled_mass**2-np.abs(centers)**2))
    x = (scaled_mass+inner)/4
    y = (scaled_mass-inner)/4
    norm_sq = np.sum(x/q+y/p)
    phases = np.exp(1j*np.angle(centers))
    return np.sqrt(x/(q*norm_sq)), phases*np.sqrt(y/(p*norm_sq)), 1/norm_sq


def check_geometry(radii, centers):
    require(np.min(1-radii-np.abs(centers)) >= -1e-13,
            "Disk extends beyond the unit disk")
    left, right = np.triu_indices(len(radii), 1)
    require(np.min(np.abs(centers[left]-centers[right])-radii[left]-radii[right]) >= -1e-12,
            "Two disk interiors overlap")


def pair_scores(left, right, p):
    q = 1-p
    i, j = np.triu_indices(len(left), 1)
    masses = q*np.abs(left)**2+p*np.abs(right)**2
    moments = sqrt(p*q)*left*right
    return masses[i]+masses[j]+2*np.abs(moments[i]-moments[j])


def full_state_scores(one_excitation, single_hole, p):
    n = len(one_excitation)
    reference = np.zeros(2**n)
    reference[0], reference[-1] = sqrt(1-p), sqrt(p)
    signal = np.zeros(2**n, complex)
    sites = np.arange(n)
    excitation_indices = 1 << (n-1-sites)
    hole_indices = (2**n-1) ^ excitation_indices
    signal[excitation_indices] = one_excitation
    signal[hole_indices] = single_hole
    states = np.arange(2**n).reshape((2,)*n)
    scores = []
    for i, j in zip(*np.triu_indices(n, 1)):
        cut = np.moveaxis(states, (i, j), (0, 1)).reshape(4, -1)
        cross = reference[cut] @ signal[cut].conj().T
        block = cross[np.ix_([0, 3], [1, 2])]
        scores.append(np.linalg.svd(block, compute_uv=False).sum()**2)
    return np.asarray(scores)


def four_disks():
    radii = np.array([1/3, 1/2, 1/3, 1/2])
    centers = (1-radii)*np.asarray([1, 1j, -1, -1j])
    return radii, centers


def one_center(n):
    peripheral = sin(pi/(n-1))
    outer = peripheral/(1+peripheral)
    radii = np.r_[1-2*outer, np.full(n-1, outer)]
    centers = np.r_[0, (1-outer)*np.exp(2j*pi*np.arange(n-1)/(n-1))]
    return radii, centers


def check_physical():
    for n, pack in ((4, four_disks()), (6, one_center(6)), (7, one_center(7)), (9, one_center(9))):
        radii, centers = pack
        check_geometry(radii, centers)
        for p in (.01, .19, .5):
            left, right, predicted = from_geometry(radii, centers, p)
            score = pair_scores(left, right, p)
            state_scores = full_state_scores(left, right, p)
            require(np.max(np.abs(score-state_scores)) < 3e-12,
                    "Physical partial trace disagrees with the pair formula")
            require(abs(np.min(state_scores)-predicted) < 3e-12,
                    "Physical minimum misses the predicted packing threshold")
            if p == .5:
                polygon = (1+sin(pi/n))/n
                require(predicted > polygon, "Candidate does not beat the regular polygon")
                print(f"Balanced n={n}: polygon {polygon:.9f}, packing {predicted:.9f}")


def square_shell(k, kappa):
    side = 2**(-k)
    radius = 16*kappa*side**2
    per_side = floor(side/(4*radius))
    require(per_side >= 2, "Not yet in the shell regime")
    coords = radius*(1+2*np.arange(per_side))
    centers = side+coords[:, None]+1j*coords[None, :]
    centers = centers.flatten()
    return np.full(len(centers), radius), centers


def check_shells():
    p = .3
    q = 1-p
    kappa = (q-p)/(2*p)
    for start, stop in ((7, 8), (7, 9)):
        pieces = [square_shell(k, kappa) for k in range(start, stop+1)]
        radii, centers = (np.concatenate([pair[j] for pair in pieces]) for j in (0, 1))
        check_geometry(radii, centers)
        left, right, bound = from_geometry(radii, centers, p)
        predicted_saving = len(radii)-2*q/bound
        require(predicted_saving >= (stop-start+1)/(2048*kappa),
                "Uniform shell saving not attained")
        require(np.min(pair_scores(left, right, p)) >= bound-2e-12,
                "Shell-derived quantum encoder misses the bound")
        print(f"Imbalanced p=.30, {len(radii)} sites: equivalent saving {predicted_saving:.8f}")




def check_signed_roundtrip():
    rng = np.random.default_rng(242122)
    total = 0
    negative = 0
    for n in (3, 5, 7, 11):
        for p in (.001, .05, .22, .49, .5):
            for _ in range(15):
                x = rng.normal(size=(2, n)) + 1j*rng.normal(size=(2, n))
                left, right = x/np.linalg.norm(x)
                original_bound = np.min(pair_scores(left, right, p))
                scaled_mass = 2*((1-p)*np.abs(left)**2+p*np.abs(right)**2)/original_bound
                radii = 1-scaled_mass
                centers = 4*sqrt(p*(1-p))*left*right/original_bound
                check_geometry(radii, centers)
                negative += np.any(radii < 0)
                a, b, new_bound = from_geometry(radii, centers, p)
                require(new_bound >= original_bound-1e-12, "Reordering local costs worsened the threshold")
                require(abs(np.min(pair_scores(a, b, p))-new_bound) < 2e-12,
                        "Signed disk roundtrip misses its normalization bound")
                total += 1
    print(f"{total} signed disk roundtrips passed, including {negative} with a negative radius")


def check_crossover_constructions():
    trial_count = 0
    for n in (3, 5, 9, 25, 101, 289):
        for kappa in (0, .001, .02, 1/sqrt(n), .3, 1., 2.):
            m = ceil(sqrt(n))
            side = min(.5, 1/(4*kappa*m)) if kappa else .5
            radius = side/(2*m)
            coords = radius*(2*np.arange(m)+1)-side/2
            centers = (coords[:, None]+1j*coords[None, :]).flatten()[:n]
            radii = np.full(n, radius)
            check_geometry(radii, centers)
            p = 1/(2*(1+kappa))
            a, b, score = from_geometry(radii, centers, p)
            saving = n-2*(1-p)/score
            require(saving >= n*radius/2-1e-11, "Grid savings below the uniform lower bound")
            require(np.min(pair_scores(a, b, p)) >= score-2e-12,
                    "Grid quantum encoder misses its claimed savings")
            trial_count += 1
    print(f"{trial_count} grid encoders validated through the imbalance crossover")


def check_annulus_integral():
    """Bracket the integral by tile radii on Q(2) minus Q(1)."""
    exact = 2*pi*log(2)
    cases = 0
    for tiles_per_unit in (3, 8, 32, 64):
        j = tiles_per_unit
        lower_sum, upper_sum = 0., 0.
        for bin_x in range(-2*j, 2*j):
            for bin_y in range(-2*j, 2*j):
                if -j <= bin_x < j and -j <= bin_y < j:
                    continue
                a, b = bin_x/j, (bin_x+1)/j
                c, d = bin_y/j, (bin_y+1)/j
                min_x = 0 if a <= 0 <= b else min(abs(a), abs(b))
                min_y = 0 if c <= 0 <= d else min(abs(c), abs(d))
                maximum_squared = max(a*a, b*b)+max(c*c, d*d)
                minimum_squared = min_x*min_x+min_y*min_y
                lower_sum += 1/(j*j*maximum_squared)
                upper_sum += 1/(j*j*minimum_squared)
                cases += 1
        factor = (1+sqrt(2)/j)**2
        require(lower_sum <= exact <= upper_sum, "Annulus integral is outside brackets")
        require(exact/factor <= lower_sum and upper_sum <= exact*factor,
                "Tile radial bound is below the quadrature error")
    print(f"{cases} tiles checked against the exact square-annulus integral")


if __name__ == "__main__":
    check_physical()
    check_shells()
    check_signed_roundtrip()
    check_crossover_constructions()
    check_annulus_integral()
