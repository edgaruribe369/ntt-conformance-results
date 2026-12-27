"""Check sharp reference-rank Fisher bounds at a depolarizing channel."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


def output_and_tangent(a, delta_p, delta_c, population=None, coherence=0.):
    d, r = a.shape
    psi = a.reshape(-1)
    joint = np.outer(psi, psi.conj())
    tagged = np.zeros_like(joint)
    for i, row in enumerate(a):
        tagged[r*i:r*(i+1), r*i:r*(i+1)] = np.outer(row, row.conj())
    ref = a.T @ a.conj()
    m = np.kron(np.eye(d), ref)
    population = 1/d if population is None else population
    diagonal_coefficient = (d*population-1)/(d-1)
    rho = (diagonal_coefficient-coherence)*tagged + coherence*joint + (1-population)/(d-1)*m
    tangent = delta_p / (d-1) * (d * tagged - m) + delta_c * (joint - tagged)
    return rho, tangent


def information(rho, tangent, use_bkm):
    roots, vecs = np.linalg.eigh(rho)
    encoded = np.abs(vecs.conj().T @ tangent @ vecs)**2
    x, y = np.meshgrid(roots, roots)
    if use_bkm:
        divided = np.abs(x-y) > 5e-13
        weights = np.divide(np.log(x)-np.log(y), x-y, out=2/(x+y), where=divided)
    else:
        weights = 2 / (x+y)
    return float(np.sum(encoded * weights))


def ceiling(d, r, delta_p, delta_c):
    z = delta_p / (d-1)
    a = delta_c**2
    b = d*d*z*z-a
    return d * (a*r + b * (1 if b >= 0 else r/d) - d*z*z)


def pure_probe(d, r, rng):
    g = rng.standard_normal((d, r)) + 1j*rng.standard_normal((d, r))
    isometry, _ = np.linalg.qr(g, mode="reduced")
    weights = rng.dirichlet(np.full(r, 1.5))
    return isometry * np.sqrt(weights)[None,:]


def flat_fourier(d, r):
    rows = np.arange(d)[:,None]
    columns = np.arange(r)[None,:]
    return np.exp(2j*np.pi * rows * columns / d) / np.sqrt(d*r)


def qutrit_examples():
    for delta_p, delta_c, favor in ((0., 1., "Fourier"), (1., 1., "coordinate")):
        d, r = 3, 2
        a = flat_fourier(d,r)
        b = np.eye(d,r,dtype=complex)/np.sqrt(r)
        frame_fisher = information(*output_and_tangent(a,delta_p,delta_c), True)
        coordinate_fisher = information(*output_and_tangent(b,delta_p,delta_c), True)
        print(f"Qutrit rank-2 tangent (P',c')=({delta_p:g},{delta_c:g}): "
              f"Fourier={frame_fisher:.9f}, coordinate={coordinate_fisher:.9f}; {favor} optimal")


def direct_kl(a, b):
    ax = np.linalg.eigvalsh(a)
    bx, eigenvectors = np.linalg.eigh(b)
    diag_a = np.diag(eigenvectors.conj().T @ a @ eigenvectors).real
    return float(ax @ np.log(ax) - diag_a @ np.log(bx))


def check_relative_entropy(rng):
    errors = []
    step = 3e-5
    for d in (3, 5, 8):
        for r in range(1,d+1):
            for angle in (0.1, 0.7, 1.2, 1.55):
                dp, dc = np.cos(angle), np.sin(angle)
                rho, tangent = output_and_tangent(pure_probe(d,r,rng), dp, dc)
                exact = information(rho, tangent, True)
                estimate = sum(direct_kl(rho+sign*step*tangent, rho) for sign in (1,-1)) / step**2
                error = abs(estimate-exact)
                assert error < 5e-5, (d,r,angle,error)
                errors.append(error)
    print(f"{len(errors)} central relative-entropy Hessians checked; max discrepancy {max(errors):.3g}")


def check_signed_examples():
    for d in range(3, 11):
        p = d/(d+1)
        sigma = np.sqrt(d)/(d+1)
        c = -(1-p)/(d-1)
        for r in range(1, d+1):
            frame = flat_fourier(d,r)
            coordinate = np.eye(d,r,dtype=complex)/np.sqrt(r)
            data = [output_and_tangent(probe, sigma, -d*sigma/(d-1), p, c)
                    for probe in (frame, coordinate)]
            frame_info, coordinate_info = [information(*item, True) for item in data]
            exact = d*(2-1/r)/(d-1+1/r)
            assert abs(frame_info-exact) < 1e-10
            assert abs(information(*data[0], False)-frame_info) < 1e-10
            if 1 < r < d:
                assert frame_info > coordinate_info+1e-6
            if d <= 4 and r == 2:
                print(f"Signed-face d={d} r={r}: Fourier={frame_info:.9f}, "
                      f"coordinate={coordinate_info:.9f}")
    print("52 signed-face tight-frame formulas checked in d=3..10")


def main():
    rng = np.random.default_rng(19219)
    tested, gap = 0, 0.
    for d in range(2, 13):
        for r in range(1, d+1):
            angular = (0., np.pi/8, np.pi/4, np.arctan(d/(d-1)), np.pi/2, 3*np.pi/4)
            for angle in angular:
                dp, dc = np.cos(angle), np.sin(angle)
                bound = ceiling(d, r, dp, dc)
                coord = np.eye(d,r,dtype=complex)/np.sqrt(r)
                frame = flat_fourier(d,r)
                opt = frame if d*d*(dp/(d-1))**2 < dc**2 else coord
                for bkm in (True, False):
                    attained = information(*output_and_tangent(opt,dp,dc),bkm)
                    assert abs(attained-bound) < 1e-9, (d,r,dp,dc,attained,bound)
                for _ in range(3):
                    rho, tangent = output_and_tangent(pure_probe(d,r,rng),dp,dc)
                    sld = information(rho,tangent,False)
                    bkm = information(rho,tangent,True)
                    assert sld <= bkm+1e-9 and bkm <= bound+1e-9, (d,r,dp,dc,sld,bkm,bound)
                    tested += 1
                    gap = max(gap,bkm-bound)
    print(f"{tested} arbitrary rank-constrained complex probes checked; largest BKM excess {gap:.3g}")
    qutrit_examples()
    check_relative_entropy(rng)
    check_signed_examples()


if __name__ == "__main__":
    main()
