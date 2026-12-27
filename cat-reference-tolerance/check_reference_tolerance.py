"""Validate diagonal-reference-return decoders and their scaling."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations
from math import hypot, sqrt

import numpy as np


def require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


def leakages(p, delta):
    """Rotate the two output branches so that transverse terms cancel."""
    q = 1 - p
    require(0 <= delta <= p and delta < .5, "Unsupported reference tolerance")
    return (delta*(p-delta)/(q*(1-2*delta)),
            delta*(q-delta)/(p*(1-2*delta)))


def terms(p, delta, n):
    """Terms multiplying the excitation and complement amplitudes."""
    q = 1 - p
    leak_zero, leak_one = leakages(p, delta)
    excitation = (1-leak_zero)*sqrt(2*q/n)
    complement = sqrt(p*q)*(
        sqrt(leak_zero*(1-leak_zero))+sqrt(leak_one*(1-leak_one)))
    return excitation, complement


def decoder(block, p, delta):
    """Polar-align the nonconstant input words and rotate each output branch."""
    left, _, right = np.linalg.svd(block)
    alignment = left @ right
    anchored = np.zeros((4, 4), dtype=complex)
    anchored[[0, 1], [0, 3]] = 1
    anchored[np.ix_([2, 3], [1, 2])] = alignment
    leak_zero, leak_one = leakages(p, delta)
    rotation = np.eye(4)
    for branch, sine in enumerate((sqrt(leak_zero), -sqrt(leak_one))):
        cosine = sqrt(1-sine*sine)
        rotation[np.ix_([branch, branch+2], [branch, branch+2])] = (
            (cosine, -sine), (sine, cosine))
    unitary = rotation @ anchored
    require(np.max(abs(unitary.conj().T@unitary-np.eye(4))) < 3e-14,
            "Invalid decoder isometry")
    return unitary


def decode(operator, unitary):
    """Apply the pair isometry and trace its two-dimensional ancilla."""
    result = unitary@operator@unitary.conj().T
    return np.trace(result.reshape(2, 2, 2, 2), axis1=1, axis2=3)


def cat_words(n, p):
    reference = np.zeros(2**n)
    complement = np.zeros(2**n)
    reference[0], reference[-1] = sqrt(1-p), sqrt(p)
    complement[0], complement[-1] = sqrt(p), -sqrt(1-p)
    return reference, complement


def pair_index(n):
    bits = np.arange(2**n).reshape((2,)*n)
    for i, j in combinations(range(n), 2):
        yield np.moveaxis(bits, (i, j), (0, 1)).reshape(4, -1)


def check_uniform_encoders():
    matches = 0
    for n in (5, 7, 9):
        sites = 1 << np.arange(n)
        for p in (.09, .3, .5):
            cat, other_cat = cat_words(n, p)
            for delta in (0., min(.2/n, p/2), min(1.4/n, p/2)):
                excitation, complement = terms(p, delta, n)
                value = hypot(excitation, complement)
                beta, gamma = excitation/value, complement/value
                codeword = gamma*other_cat
                codeword[sites] = beta/sqrt(n)
                require(abs(np.vdot(cat, codeword)) < 3e-14,
                        "Codeword not orthogonal to the reference")
                require(abs(np.linalg.norm(codeword)-1) < 3e-14,
                        "Codeword is not normalized")
                for indices in pair_index(n):
                    crossed = cat[indices] @ codeword[indices].T
                    block = crossed[np.ix_([0, 3], [1, 2])]
                    unitary = decoder(block, p, delta)
                    output = decode(cat[indices]@cat[indices].T, unitary)
                    require(np.max(abs(output-np.diag([1-delta, delta]))) < 3e-14,
                            "Decoded reference is not diagonal with expected leakage")
                    observed = decode(crossed, unitary)[0, 1]
                    require(abs(observed-value) < 3e-14,
                            "Physical coherence differs from the exact witness")
                    matches += 1
    print(f"{matches} flagged-pair reference and coherence checks passed")


def check_anchored_signals():
    """Test the same decoder on arbitrary complex two-layer signals."""
    rng = np.random.default_rng(271226)
    checks = 0
    for n, p in ((5, .13), (6, .45), (8, .5)):
        cat, other_cat = cat_words(n, p)
        excitations = 1 << np.arange(n)
        holes = (2**n-1) ^ excitations
        delta = min(.7/n, p/2)
        gamma = .47
        beta = sqrt(1-gamma*gamma)
        leakages_on_branches = np.asarray(leakages(p, delta))
        _, complement = terms(p, delta, n)
        for _ in range(8):
            coefficients = rng.normal(size=(2, n))+1j*rng.normal(size=(2, n))
            coefficients /= np.linalg.norm(coefficients)
            anchor = np.zeros(2**n, dtype=complex)
            anchor[excitations], anchor[holes] = coefficients
            signal = beta*anchor+gamma*other_cat
            for indices in pair_index(n):
                crossed = cat[indices] @ anchor[indices].conj().T
                block = crossed[np.ix_([0, 3], [1, 2])]
                left, singular, _ = np.linalg.svd(block)
                row_contributions = (abs(left)**2) @ singular
                predicted = (beta*((1-leakages_on_branches)@row_contributions)
                             + gamma*complement)
                physical = cat[indices] @ signal[indices].conj().T
                value = decode(physical, decoder(block, p, delta))[0, 1]
                require(abs(value-predicted) < 3e-14, "Row contribution mismatch")
                lower = beta*(1-max(leakages_on_branches))*singular.sum()
                require(value.real >= lower+gamma*complement-3e-14,
                        "Polar-aligned lower bound was not attained")
                checks += 1
    print(f"{checks} arbitrary-signal polar decoder comparisons passed")


def check_scaling():
    checked = 0
    for p in (.09, .24, .35, .5):
        q = 1 - p
        for tau in (.1, .7, 2.5):
            n = 2**20
            excitation, complement = terms(p, tau/n, n)
            observed = n*(excitation**2+complement**2)
            first_correction = -4*p*tau+(3-1/(p*q))*tau**2
            require(abs(observed-(2*q+tau)) < 6e-5, "Scaled witness limit")
            require(abs(n*(observed-(2*q+tau))-first_correction) < .001,
                    "First finite-size term differs")
            checked += 1
    print(f"{checked} large-n witness limits and finite-size coefficients checked")


def check_two_quadratures():
    n, p, delta = 12, .3, 1/12
    q = 1-p
    excitation, complement = terms(p, delta, n)
    value = hypot(excitation, complement)
    beta, gamma = excitation/value, complement/value
    leak_zero, _ = leakages(p, delta)
    cat, other_cat = cat_words(n, p)
    signal = gamma*other_cat
    signal[1 << np.arange(n)] = beta/sqrt(n)
    minimum_b, minimum_transverse = 1., 1.
    x, y = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])
    for cut in pair_index(n):
        cross = cat[cut]@signal[cut].T
        unitary = decoder(cross[np.ix_([0, 3], [1, 2])], p, delta)
        ref_output = decode(cat[cut]@cat[cut].T, unitary)
        require(np.max(abs(ref_output-np.diag([1-delta, delta]))) < 3e-14,
                "Reference tolerance differs in the two-quadrature example")
        crossed = decode(cross, unitary)
        b, c = crossed[0, 1], crossed[1, 0]
        expected_c = gamma*complement-beta*leak_zero*sqrt(2*q/n)
        require(abs(b-value) < 3e-14 and abs(c-expected_c) < 3e-14,
                "Cross entries disagree with the witness")
        out_x, out_y = crossed+crossed.conj().T, -1j*(crossed-crossed.conj().T)
        recovered_b = (np.trace(x@out_x)+np.trace(y@out_y)
                       +1j*(np.trace(x@out_y)-np.trace(y@out_x)))/4
        require(abs(recovered_b-b) < 3e-14, "Phase-cycled estimator disagrees")
        minimum_b = min(minimum_b, abs(b))
        minimum_transverse = min(minimum_transverse, abs(abs(b)-abs(c)))
    print(f"12 qubits, p=.30, delta=1/12, all 66 pairs: |b|^2={minimum_b**2:.9f}, "
          f"two-quadrature gain^2={minimum_transverse**2:.9f}, exact benchmark={2*q/n:.9f}")


def check_vanishing_branch():
    n = 2**26
    comparisons = 0
    for minority_scale in (.01, .25, 2., 50.):
        p = minority_scale/n
        q = 1-p
        for tau in (.003, .1, 1.):
            delta = tau/n
            t = min(delta/p, .5)
            leak_one = (1-sqrt(p))*t
            product = (p/q)**2*leak_one*(1-leak_one)
            leak_zero = 2*product/(1+sqrt(1-4*product))
            require(q*leak_zero+p*leak_one <= delta, "Diagonal leak exceeds budget")
            finite = 2*q*(1-leak_zero)**2+n*p*leak_one*(1-leak_one)/q
            require(abs(finite-(2+minority_scale*t*(1-t))) < .001,
                    "Vanishing-branch lower limit")
            comparisons += 1
    print(f"{comparisons} vanishing-branch diagonal constructions checked")


if __name__ == "__main__":
    check_uniform_encoders()
    check_anchored_signals()
    check_scaling()
    check_two_quadratures()
    check_vanishing_branch()
