"""Verify flagship pair Bell fidelity through full state-vector partial traces."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations
from math import pi, sin, sqrt

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def cat(n, p):
    result = np.zeros(2**n)
    result[0], result[-1] = sqrt(1-p), sqrt(p)
    return result


def path(n, p):
    m = (n-1)//2
    index = np.arange(n)
    mass = np.where(index % 2, m-index//2, index//2)/(m*(m+1))
    return np.sqrt((1-p)*mass), (-1.)**index*np.sqrt(p*mass)


def winding(n, p):
    q = 1-p
    h = pi/(2*n)
    overlap = sqrt(1-4*p*q*sin(h)**2)
    left = np.full(n, sqrt((1+(q-p)/overlap)/(2*n)))
    right = np.exp(1j*np.arange(n)*(pi-pi/n))*sqrt((1-(q-p)/overlap)/(2*n))
    return left, right


def single_scores(left, right, p, edges):
    """Return single-layer nonconstant probability and aligned coherence."""
    q = 1-p
    mass = abs(left)**2+abs(right)**2
    t = q*abs(left)**2+p*abs(right)**2
    z = sqrt(p*q)*left*right
    i, j = np.array(edges).T
    return mass[i]+mass[j], np.sqrt(t[i]+t[j]+2*abs(z[i]-z[j]))


def codeword(n, left, right, beta, bulk):
    """Mix the single layers with the orthogonal bulk Hamming layers."""
    excitation = 1 << np.arange(n-1, -1, -1)
    hole = (2**n-1)^excitation
    result = np.zeros(2**n, complex)
    result[excitation] = beta*left
    result[hole] = beta*right
    for word, weight in bulk.items():
        require(word.bit_count() in range(2, n-1), "Bulk word overlaps a reserved layer")
        result[word] = sqrt(max(0., (1-beta**2)*weight))
    require(abs(np.linalg.norm(result)-1) < 8e-13, "Incorrect codeword mass")
    return result


def cycle_bulk(n, missed):
    """Put one color of each alternating cut on its own basis word."""
    bits = np.arange(n) % 2
    weights = 1 << np.arange(n-1, -1, -1)
    result = {}
    for edge, probability in enumerate(missed):
        word = int(np.dot(weights, np.roll(bits, (edge+1) % n)))
        require(word not in result, "Max-cut words must be distinct")
        result[word] = probability
    return result


def decode(operator, unitary):
    result = unitary@operator@unitary.conj().T
    return np.trace(result.reshape(2, 2, 2, 2), axis1=1, axis2=3)


def check_pair(reference, signal, cut, expect_population, expect_coherence):
    zero, one = reference[cut], signal[cut]
    cross = zero@one.conj().T
    left, _, right = np.linalg.svd(cross[np.ix_([0, 3], [1, 2])])
    unitary = np.zeros((4, 4), complex)
    unitary[[0, 1], [0, 3]] = 1
    unitary[np.ix_([2, 3], [1, 2])] = left@right
    out_zero = decode(zero@zero.conj().T, unitary)
    out_one = decode(one@one.conj().T, unitary)
    out_cross = decode(cross, unitary)
    require(np.max(abs(out_zero-np.diag([1, 0]))) < 1e-13, "Reference not returned exactly")
    require(abs(out_one[1, 1]-expect_population) < 2e-13, "Population formula failed")
    require(abs(out_cross[0, 1]-expect_coherence) < 2e-13, "Coherence formula failed")
    bell_output = np.block([[out_zero, out_cross], [out_cross.conj().T, out_one]])/2
    bell_word = np.array([1, 0, 0, 1])/sqrt(2)
    require(abs(np.trace(bell_output)-1) < 1e-13, "Choi normalization failed")
    require(np.linalg.eigvalsh(bell_output).min() > -2e-13, "Choi matrix is not positive")
    fidelity = np.vdot(bell_word, bell_output@bell_word).real
    require(abs(fidelity-(1+expect_population+2*expect_coherence)/4) < 2e-13,
            "Bell fidelity formula failed")
    return fidelity, out_one[0, 1], 2*bell_output


def state_scores(n, p, edges, signal, population, coherence):
    reference = cat(n, p)
    labels = np.arange(2**n).reshape((2,)*n)
    fidelities = []
    for e, (i, j) in enumerate(edges):
        cut = np.moveaxis(labels, (i, j), (0, 1)).reshape(4, -1)
        fidelity, offdiag, _ = check_pair(reference, signal, cut, population[e], coherence[e])
        if n >= 7:
            require(abs(offdiag) < 2e-13,
                    "Expected the single and bulk codeword to decode diagonally")
        fidelities.append(fidelity)
    return np.array(fidelities)


def cycle_example(n, p, use_path, flatten):
    edges = [(i, (i+1) % n) for i in range(n)]
    left, right = path(n, p) if use_path else winding(n, p)
    t, eta = single_scores(left, right, p, edges)
    mean_eta = eta.mean()
    cut_fraction = (n-1)/n
    beta = min(1., mean_eta/(cut_fraction-2/n))
    d = beta*beta*t+2*beta*eta
    filler = 1-beta*beta
    if flatten and filler > 1e-14:
        missed = 1/n+(d-d.mean())/filler
    else:
        missed = np.full(n, 1/n)
    require(abs(missed.sum()-1) < 1e-13 and missed.min() > -1e-13,
            "Missed-edge distribution is not feasible")
    population = beta*beta*t+filler*(1-missed)
    fidelity = state_scores(n, p, edges, codeword(n, left, right, beta, cycle_bulk(n, missed)),
                            population, beta*eta)
    expected_mean = (1+cut_fraction-(cut_fraction-2/n)*beta*beta+2*beta*mean_eta)/4
    require(abs(fidelity.mean()-expected_mean) < 2e-13, "Exact mean value mismatch")
    if flatten:
        require(max(abs(fidelity-expected_mean)) < 2e-13, "Pair fidelity was not equalized")
    _, path_score = single_scores(*path(n, p), p, edges)
    _, winding_score = single_scores(*winding(n, p), p, edges)
    require(abs(mean_eta-max(winding_score.mean(), path_score.mean())) < 2e-13,
            "Chosen encoder was not mean-coherence optimal")
    return fidelity, beta, missed


def check_cycles():
    full_count = 0
    for n in (5, 7, 9, 11, 13, 15):
        for p in (.03, .1, .3, .5):
            use_path = 4*p*(1-p) > 1/(n*sin(pi/(2*n)))**2
            flatten = n >= 9 or not use_path
            fidelity, beta, missed = cycle_example(n, p, use_path, flatten)
            full_count += len(fidelity)
    for n in range(9, 1002, 2):
        m = (n-1)//2
        beta = (sqrt(m)+sqrt(m+1))/(n-3)
        low_to_equalize = (1-beta*beta*(1+2/(n+1))-2*sqrt(m/(m+1))/(n-3))/n
        require(low_to_equalize > 0, "Analytic missed-edge numerator is not positive")
    print(f"{full_count} full-state odd-cycle Bell comparisons passed")
    print("497 odd lengths n=9 to 1001 satisfy the missed-edge nonnegativity check")
    for n, p in ((5, .5), (7, .5), (9, .5), (9, .03)):
        use_path = p == .5
        fidelity, beta, missed = cycle_example(n, p, use_path, n >= 9)
        print(f"Cycle n={n}, p={p:.2f}, layer amplitude={beta:.9f}, "
              f"mean Bell fidelity={fidelity.mean():.9f}, least={fidelity.min():.9f}")



def check_even_cycles():
    count = 0
    for n in (4, 6, 8, 10, 12):
        edges = [(i, (i+1) % n) for i in range(n)]
        mask = int(np.dot(np.arange(n) % 2, 1 << np.arange(n-1, -1, -1)))
        for p in (.03, .3, .5):
            left = np.full(n, sqrt((1-p)/n))
            right = np.sqrt(p/n)*(-1.)**np.arange(n)
            t, eta = single_scores(left, right, p, edges)
            beta = min(1., sqrt(2/n)/(1-2/n))
            signal = codeword(n, left, right, beta, {mask: 1.})
            scores = state_scores(n, p, edges, signal, beta*beta*t+1-beta*beta, beta*eta)
            expected = (1.5+sqrt(2))/4 if n == 4 else .5+1/(2*(n-2))
            require(max(abs(scores-expected)) < 2e-13, "Even-cycle Bell optimum disagrees")
            count += len(scores)
    print(f"{count} even-cycle Bell comparisons passed")


def check_all_pairs():
    """Check a packing-derived seven-site single layer plus balanced cut filler."""
    n, p = 7, .5
    m = n//2
    left = np.full(n, 1/sqrt(2*n))
    left[0] = 1/sqrt(n)
    right = np.r_[0, np.exp(1j*pi*np.arange(6)/3)/sqrt(2*n)]
    edges = list(combinations(range(n), 2))
    t, eta = single_scores(left, right, p, edges)
    cut_fraction = 2*m*(n-m)/(n*(n-1))
    layer_amplitude = min(1., eta.mean()/(cut_fraction-2/n))
    cuts = [sum(1 << (n-1-i) for i in sites) for sites in combinations(range(n), m)]
    bulk = {mask: 1/len(cuts) for mask in cuts}
    signal = codeword(n, left, right, layer_amplitude, bulk)
    population = layer_amplitude**2*t+(1-layer_amplitude**2)*cut_fraction
    observed = state_scores(n, p, edges, signal, population, layer_amplitude*eta)
    require(abs(min(eta)**2-3/14) < 1e-13, "Packing witness threshold disagrees")
    print(f"Complete graph n=7 at balance: {len(edges)} pair partial traces passed; "
          f"witness mean Bell fidelity={observed.mean():.9f}, least={observed.min():.9f}")


def check_worst_input():
    total = 0
    for n, p in ((6, .5), (7, .5), (9, .03), (9, .5), (11, .5)):
        i = np.arange(n)
        edges = [(j, (j+1) % n) for j in i]
        if n % 2 == 0:
            left = np.full(n, sqrt((1-p)/n))
            right = np.sqrt(p/n)*(-1.)**i
            mask = int(np.dot(i % 2, 1 << (n-1-i)))
            bulk, cut_fraction = {mask: 1.}, 1.
        else:
            choose_path = 4*p*(1-p) > 1/(n*sin(pi/(2*n)))**2
            left, right = path(n, p) if choose_path else winding(n, p)
            bulk, cut_fraction = cycle_bulk(n, np.full(n, 1/n)), 1-1/n
        t, eta = single_scores(left, right, p, edges)
        amplitude = eta.mean()
        gap = cut_fraction-2/n
        factor = 1+amplitude**2/gap
        z_star = factor/(factor+cut_fraction)
        beta = amplitude*cut_fraction/(gap+amplitude**2)
        signal = codeword(n, left, right, beta, bulk)
        reference = cat(n, p)
        labels = np.arange(2**n).reshape((2,)*n)
        population = beta**2*t+(1-beta**2)*cut_fraction
        channels = []
        for edge, (a, b) in enumerate(edges):
            cut = np.moveaxis(labels, (a, b), (0, 1)).reshape(4, -1)
            _, offdiag, choi = check_pair(reference, signal, cut,
                                         population[edge], beta*eta[edge])
            require(abs(offdiag) < 2e-13, "Worst-input channel is not canonical")
            channels.append(choi)
        mean_choi = np.mean(channels, axis=0)
        predicted_min = cut_fraction*factor/(cut_fraction+factor)
        for z in [*np.linspace(0., 1., 25), z_star]:
            for coherence in (0., .4*sqrt(z*(1-z))*np.exp(.7j)):
                density = np.array([[1-z, coherence], [np.conj(coherence), z]])
                vector = density.T.reshape(-1)
                observed = np.vdot(vector, mean_choi@vector).real
                expected = ((1-z)**2+z*z*population.mean()+2*z*(1-z)*beta*amplitude
                            +(1-population.mean())*abs(coherence)**2)
                require(abs(observed-expected) < 2e-13, "Purified-input fidelity mismatch")
                require(observed >= predicted_min-2e-13, "State below exact minimum")
                if z == z_star and coherence == 0:
                    require(abs(observed-predicted_min) < 2e-13, "Saddle not attained")
                total += 1
        if n == 9 and p == .5:
            print(f"Cycle n=9, p=.50: averaged-channel worst-input fidelity={predicted_min:.9f}")
    print(f"{total} purified-input fidelity evaluations on exact constructed channels passed")


if __name__ == "__main__":
    check_cycles()
    check_even_cycles()
    check_all_pairs()
    check_worst_input()
