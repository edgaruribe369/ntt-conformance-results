"""Validate the balance-window formula and construct feasible tiled encoders."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import ceil, floor, isqrt, log1p, pi, sqrt

import numpy as np


F = 1 / (2 * sqrt(3))


def require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


def log_differences(z):
    """Evaluate z-log(1+z) and (1+z)log(1+z)-z without cancellation."""
    if z >= .01:
        return z-log1p(z), (1+z)*log1p(z)-z
    terms = [(-1)**k * z**k for k in range(2, 13)]
    return (sum(term/k for k, term in enumerate(terms, 2)),
            sum(term/(k*(k-1)) for k, term in enumerate(terms, 2)))


def window(lam):
    if lam == 0:
        alpha = sqrt(pi*F)
        return alpha, alpha
    a = 2*lam
    target = a*a/(2*pi*F)
    lo, hi = 0., max(1., 2*target)
    while log_differences(hi)[0] < target:
        hi *= 2
    for _ in range(140):
        midpoint = (lo+hi)/2
        if log_differences(midpoint)[0] < target:
            lo = midpoint
        else:
            hi = midpoint
    z = (lo+hi)/2
    nu = a/z
    return nu, nu/2 + pi*F*nu*log_differences(z)[1]/a**2


def check_continuum():
    points, weights = np.polynomial.legendre.leggauss(320)
    t = (1+points)/2
    area = pi*weights*(1-t)
    values = []
    for lam in (0., 1e-6, .02, .125, .5, 1., 2., 5., 10., 20.):
        nu, value = window(lam)
        rho = F/(nu+2*lam*t)**2
        require(abs(area@rho-1) < 3e-11, "Closed-form normalizer differs from quadrature")
        gain = area@(np.sqrt(F*rho)-lam*t*rho)
        require(abs(gain-value) < 3e-11, "Closed-form value differs from primal quadrature")
        values.append(value)
    require(np.all(np.diff(values) < 0), "Window value should decrease with imbalance")
    for lam in (0., .5, 2., 5.):
        nu, value = window(lam)
        t_half = 1-sqrt(.75)
        restricted_t = t*t_half
        center_fraction = t_half*pi*F*(weights*(1-restricted_t))@(1/(nu+2*lam*restricted_t)**2)
        print(f"Window lambda={lam:.2f}: nu={nu:.9f}, normalized saving={value:.9f}, central half-radius fraction={center_fraction:.9f}")
    print(f"{len(values)} continuum formulas matched independent radial quadrature")


def tile_centers(number, side):
    """Place equal disks in one square on an explicitly staggered triangular grid."""
    rows = range(1, min(number, 2*isqrt(number)+2)+1)

    def required_width(height):
        columns = (number+height-1)//height
        return max(2*columns+(height > 1), 2+sqrt(3)*(height-1))

    height = min(rows, key=required_width)
    radius = side/required_width(height)
    columns = (number+height-1)//height
    indices = np.arange(number)
    row, column = np.divmod(indices, columns)
    x = radius*(1+2*column+row % 2)
    y = radius*(1+sqrt(3)*row)
    require(min(x.min(), y.min()) >= radius-1e-13, "Disk crosses lower tile edge")
    require(max(x.max(), y.max()) <= side-radius+1e-13, "Disk crosses upper tile edge")
    return x+1j*y, radius


def allocation(number, lam, subdivisions):
    """Approximate the continuum occupancy measure on fully contained tiles."""
    side = 1/subdivisions
    linear_edges = np.arange(-subdivisions, subdivisions)*side
    x, y = np.meshgrid(linear_edges, linear_edges, indexing="ij")
    outer = np.maximum(abs(x), abs(x+side))**2 + np.maximum(abs(y), abs(y+side))**2
    origins = (x+1j*y)[outer <= 1]
    nu, _ = window(lam)
    nodes, weights = np.polynomial.legendre.leggauss(6)
    nodes = side*(nodes+1)/2
    weights = side*weights/2
    offsets = (nodes[:, None]+1j*nodes[None, :]).ravel()
    measure = (weights[:, None]*weights[None, :]).ravel()
    squared = np.abs(origins[:, None]+offsets)**2
    b = squared/(1+np.sqrt(1-squared))
    integrals = (F/(nu+2*lam*b)**2)@measure
    integrals /= max(1., integrals.sum())
    counts = np.floor(number*integrals).astype(int)
    return origins, counts, side


def schedule(number, lam, subdivisions=None):
    """Return an admissible synthetic packing, with unused labels at the origin."""
    if subdivisions is None:
        subdivisions = ceil(number**.25)
    origins, counts, side = allocation(number, lam, subdivisions)
    require(counts.sum() <= number, "Packing uses too many sites")
    centers = np.zeros(number, dtype=complex)
    radii = np.zeros(number)
    start = 0
    for origin, count in zip(origins, counts):
        if count == 0:
            continue
        local, radius = tile_centers(count, side)
        centers[start:start+count] = origin+local
        radii[start:start+count] = radius
        start += count
    require(np.all(np.abs(centers)+radii <= 1+1e-13), "Disk crosses container boundary")
    require(np.all(np.abs(centers) >= radii-1e-13), "A disk covers the filler origin")
    return centers, radii, start


def from_packing(centers, radii, lam):
    size = len(radii)
    kappa = lam/sqrt(size)
    preferred = 1/(2*(1+kappa))
    q = 1-preferred
    y = 1-radii
    z = np.abs(centers)**2
    delta = np.sqrt(np.maximum(0, y*y-z))
    loss = z/(y+delta)
    saving = np.sum(radii-kappa*loss)
    target = 2*q/(size-saving)
    direct = np.sqrt(target*(y+delta)/(4*q))
    hole = np.exp(1j*np.angle(centers))*np.sqrt(target*(y-delta)/(4*preferred))
    return saving, target, preferred, direct, hole


def check_finite_limit():
    for lam in (0., .5, 2., 5.):
        _, limit = window(lam)
        for number in (10_000, 160_000, 810_000):
            centers, radii, count = schedule(number, lam)
            saving, _, _, _, _ = from_packing(centers, radii, lam)
            normalized = saving/sqrt(number)
            ratio = normalized/limit
            require(0 < ratio <= 1.01, "Constructive value differs from predicted window")
            if number == 810_000:
                require(ratio > .87, "Large finite construction is unexpectedly far from limit")
            print(f"lambda={lam:.2f}, n={number}: {count} disks, saving/sqrt(n)={normalized:.9f}, fraction={ratio:.6f}")


def check_state_vector():
    n, lam = 12, 2.
    centers, radii, count = schedule(n, lam, subdivisions=2)
    require(count >= 2, "Small example has no positive disk pair")
    for i in range(n):
        require(np.all(np.abs(centers[i]-centers[i+1:])+1e-13 >=
                       radii[i]+radii[i+1:]), "Small-example disks overlap")
    saving, target, p, a, b = from_packing(centers, radii, lam)
    require(abs(np.sum(abs(a)**2+abs(b)**2)-1) < 1e-13, "Invalid codeword normalization")
    indices = 1 << np.arange(n-1, -1, -1)
    reference = np.zeros(2**n)
    signal = np.zeros_like(reference, dtype=complex)
    reference[0], reference[-1] = sqrt(1-p), sqrt(p)
    signal[indices], signal[(2**n-1)^indices] = a, b
    labels = np.arange(2**n).reshape((2,)*n)
    pair_scores = []
    for i in range(n):
        for j in range(i+1, n):
            cut = np.moveaxis(labels, (i, j), (0, 1)).reshape(4, -1)
            cross = reference[cut]@signal[cut].conj().T
            block = cross[np.ix_([0, 3], [1, 2])]
            pair_scores.append(np.linalg.svd(block, compute_uv=False).sum()**2)
    observed = min(pair_scores)
    require(abs(observed-target) < 2e-12, "Partial traces did not recover the packing guarantee")
    q = 1-p
    ring = (1+sqrt((q-p)**2+4*p*q*np.sin(pi/n)**2))/n
    require(observed > ring, "Witness failed to beat the regular polygon with common magnitudes")
    print(f"12-qubit witness: p={p:.9f}, {len(pair_scores)} pairs, minimum squared coherence={observed:.9f}")
    print(f"12-qubit comparison: one-excitation floor={2*q/n:.9f}, regular-polygon floor={ring:.9f}")


if __name__ == "__main__":
    check_continuum()
    check_finite_limit()
    check_state_vector()
