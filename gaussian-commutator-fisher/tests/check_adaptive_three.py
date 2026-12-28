"""Sample the constructed three-score adaptive POVM on small matrices."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb, pi, sqrt

import numpy as np


PAULI = np.array([[[0, 1], [1, 0]],
                  [[0, -1j], [1j, 0]],
                  [[1, 0], [0, -1]]], dtype=complex)


def additive(local, copies):
    """Construct a collective sum without assuming a tensor state."""
    dimension = len(local)
    return sum(np.kron(np.eye(dimension**j),
                       np.kron(local, np.eye(dimension**(copies-j-1))))
               for j in range(copies))


def meter(kraus, spectrum, variance, random):
    """Sample the Gaussian mixture of the instrument's spectral centers."""
    values, axes = spectrum
    rows = axes.conj().T @ kraus
    probabilities = np.sum(abs(rows)**2, axis=1)
    probabilities /= probabilities.sum()
    value = random.choice(values, p=probabilities) + sqrt(variance) * random.normal()
    exponents = -(value-values)**2 / (4*variance)
    filtered = np.exp(exponents - exponents.max())[:, None] * rows
    return value, axes @ filtered


def axes_from_commutator(y):
    """Build an orthonormal pair and normal for a numerical 3-by-3 skew."""
    angular = np.array([y[2], -y[1], y[0]])
    strength = np.linalg.norm(angular)
    if strength == 0:
        return np.eye(3), 0.
    normal = angular / strength
    convenient = np.eye(3)[np.argmin(abs(normal))]
    first = convenient - np.dot(convenient, normal)*normal
    first /= np.linalg.norm(first)
    second = np.cross(normal, first)
    return np.array([first, second, normal]), strength


def one_sample(tangents, spectra, nu, height, random):
    size = len(tangents[0])
    kraus = np.eye(size)
    coarse_values = []
    for spectrum in spectra:
        value, kraus = meter(kraus, spectrum, nu**2, random)
        coarse_values.append(value)
    axes, strength = axes_from_commutator(coarse_values)
    rotated = np.einsum('ij,jab->iab', axes, tangents)
    numeric = np.zeros(3)
    for slot, variance in ((1, max(height, strength)/2), (0, height), (2, height)):
        numeric[slot], kraus = meter(kraus, np.linalg.eigh(rotated[slot]), variance, random)
    outcome = axes.T @ numeric
    norm_sq = np.sum(abs(kraus)**2)
    multiplied = kraus @ tangents
    score = np.einsum('ij,kij->k', kraus.conj(), multiplied).real / norm_sq
    conditional = np.sum(abs(multiplied)**2, axis=(1, 2)) / norm_sq
    risk = np.sum(abs(outcome[:, None, None]*kraus - multiplied)**2, axis=(1, 2)) / norm_sq
    tracked_risk = conditional - score**2 + (outcome-score)**2
    np.testing.assert_allclose(risk, tracked_risk, atol=2e-12)
    rotated_risk = np.sum(abs(numeric[:, None, None]*kraus - kraus @ rotated)**2, axis=(1, 2)) / norm_sq
    np.testing.assert_allclose(risk.sum(), rotated_risk.sum(), atol=2e-12)
    return score, risk, strength


def simulate(copies, weights, seed, samples=3200):
    """Estimate the center FI and pointer RMS with independent outcomes."""
    local = np.sqrt(weights)[:, None, None] * PAULI
    tangents = np.array([additive(operator, copies) for operator in local])
    commutators = [-1j*(tangents[i] @ tangents[j]-tangents[j] @ tangents[i])
                   for i, j in ((0, 1), (0, 2), (1, 2))]
    spectra = [np.linalg.eigh(commutator) for commutator in commutators]
    random = np.random.default_rng(seed)
    nu = height = copies**(1/3)
    scores = np.empty((samples, 3))
    risk = np.empty_like(scores)
    strength = np.empty(samples)
    for index in range(samples):
        scores[index], risk[index], strength[index] = one_sample(tangents, spectra, nu, height, random)
    se_mean = scores.std(axis=0, ddof=1)/sqrt(samples)
    assert np.all(abs(scores.mean(axis=0)) < 5*se_mean)
    information = (scores**2).mean(axis=0)
    deficit = copies*np.array(weights) - information
    assert np.all(deficit > -0.05)
    assert np.all(deficit <= risk.mean(axis=0)+0.07)
    print(f"n={copies}, weights={weights}: summed FI deficit {deficit.sum():.6f}, "
          f"mean squared pointer error {risk.mean(axis=0).sum():.6f}, "
          f"mean coarse canonical magnitude {strength.mean():.6f}")


def isotropic_exact(copies):
    """Exact Schur spin formula in unnormalized Pauli units."""
    dimension = 2**copies
    spin_twice_min = copies % 2
    weighted = 0
    multiplet_totals = 0
    for spin_twice in range(spin_twice_min, copies+1, 2):
        lower = (copies-spin_twice)//2
        multiplicity = comb(copies, lower) - (comb(copies, lower-1) if lower else 0)
        sector_dimension = (spin_twice+1)*multiplicity
        weighted += 2*spin_twice*sector_dimension
        multiplet_totals += sector_dimension
    assert multiplet_totals == dimension
    return weighted/dimension


def spin_checks():
    for copies in range(1, 100):
        walk = copies * (comb(copies-1, (copies-1)//2)/2**(copies-1))
        central_atom = comb(copies, copies//2)/2**copies if copies%2 == 0 else 0
        closed_form = 4*walk - 2 + 2*central_atom
        np.testing.assert_allclose(isotropic_exact(copies), closed_form, atol=2e-12)
    ratio = isotropic_exact(2500)/sqrt(2500)
    expected = 4*sqrt(2/pi)
    assert abs(ratio-expected) < 0.05
    print(f"99 exact spin sums match the binomial formula; n=2500 ratio "
          f"{ratio:.6f}, Gaussian limit {expected:.6f}")


def main():
    simulate(1, (1, 1, 1), 31010)
    simulate(2, (1, .4, 1.3), 31011)
    simulate(3, (.7, 1.5, .6), 31012)
    spin_checks()


if __name__ == '__main__':
    main()
