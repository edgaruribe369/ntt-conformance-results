"""Check three-qubit decoders and the cycle variance estimate."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import pi, sqrt

import numpy as np


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pair_amplitudes(reference, codeword):
    amplitudes = []
    for erased in (2, 0, 1):
        surviving = tuple(i for i in range(3) if i != erased)
        left = reference.reshape((2, 2, 2)).transpose(*surviving, erased)
        right = codeword.reshape((2, 2, 2)).transpose(*surviving, erased)
        cross = left.reshape(4, 2) @ right.reshape(4, 2).conj().T
        block = cross[np.ix_([0, 3], [1, 2])]
        polar_left, singular, polar_right = np.linalg.svd(block)
        alignment = polar_left @ polar_right
        result = np.trace(alignment.conj().T @ block).real
        require(abs(result - singular.sum()) < 1e-13, "Polar-alignment failure")
        amplitudes.append(result)
    return np.array(amplitudes)


def codewords(probability):
    p, q = probability, 1 - probability
    reference = np.zeros(8)
    reference[0], reference[7] = sqrt(q), sqrt(p)
    r = q - p
    rho = sqrt(r*r + 3*p*q)
    uniform = np.zeros(8, dtype=complex)
    focused = np.zeros(8)
    if r*r >= 0.5:
        u = sqrt(max(0, 4 - 2/(r*r)))
        v = (1 + 1/r)/sqrt(2)
    else:
        u, v = 0, 1
    norm = sqrt(q*u*u + 2*v*v)
    for i in range(3):
        one = 1 << (2-i)
        hole = 7 ^ one
        uniform[one] = sqrt((1 + r/rho)/6)
        uniform[hole] = sqrt((1 - r/rho)/6) * np.exp(2j*pi*i/3)
        focused[one] = sqrt(q)*[u, v, v][i]/norm
        focused[hole] = sqrt(p)*[0, -v, v][i]/norm
    for word in (uniform, focused):
        require(abs(np.linalg.norm(word)-1) < 1e-13, "Invalid norm")
        require(abs(np.vdot(reference, word)) < 1e-13, "Invalid code space")
    return reference, uniform, focused


def assay():
    epsilon_values = [0.001, 3/7, 4/9, 0.5, 1.0, *np.linspace(.01, .99, 99)]
    for epsilon in epsilon_values:
        p = (1-sqrt(1-epsilon))/2
        reference, uniform, focused = codewords(p)
        hs = pair_amplitudes(reference, uniform)
        hf = pair_amplitudes(reference, focused)
        expected_hs = sqrt((1 + sqrt(1-epsilon/4))/3)
        r = sqrt(1-epsilon)
        if epsilon <= .5:
            total = sqrt(3+2*r+1/r)
            expected_hf = [(1+r)/total, (1+r)/(r*total), (1+r)/total]
        else:
            expected_hf = [1/sqrt(2), 1, 1/sqrt(2)]
        require(max(abs(hs-expected_hs)) < 1e-12, "Uniform witness failed")
        require(max(abs(hf-expected_hf)) < 1e-12, "Focused witness failed")
        predicted = expected_hs if epsilon <= 3/7 else np.mean(expected_hf)
        require(abs(max(np.mean(hs), np.mean(hf))-predicted) < 1e-12,
                "Three-regime gain check failed")
    print(f"{len(epsilon_values)} triangle reference weights checked by partial trace and polar alignment")


def variance():
    rng = np.random.default_rng(28624)
    case_count = 0
    for n in (3, 5, 7, 9, 17, 31, 101, 301):
        for _ in range(100):
            p = rng.random(n)
            b, a = np.sqrt(p), np.sqrt(1-p)
            next_a = np.roll(a, -1)
            g = np.dot(b-next_a, b-next_a)
            total = np.dot(b+next_a, b+next_a)
            l = g*total
            x = (-1.)**np.arange(n)*(2*p-1)
            amplitude = max(abs(x))
            following = np.r_[x[1:], -x[0]]
            r = (b+next_a)**2
            integral = np.dot(r, (x*x+following*following)/2
                              -(x-following)**2/6)/total
            require(integral <= 4*l/pi**2 + 1e-13, "Fourier bound failed")
            error = amplitude**2 + 8*amplitude*(1+amplitude) + 8/3*(1+amplitude)**2
            require(np.dot(x, x)/n <= (4/pi**2+error/(2*n*total))*l+1e-13,
                    "Discrete variance bound failed")
            case_count += 1
    print(f"{case_count} seeded variance and quadrature checks passed")


def constants():
    s = Fraction(18, 5*49)
    lower = (1-Fraction("0.548")-Fraction(1, 49))*(Fraction(9, 34))**2
    upper = s/3 + Fraction(3, 20)*4*s*s/(1-4*s)
    require(lower > upper, "Analytic harmonic gap failed")
    require(Fraction("0.684")**2 < Fraction("0.495")*(1-Fraction(1, 49)),
            "Analytic quadratic gap failed")
    print("Exact rational endpoint comparisons passed")


if __name__ == "__main__":
    assay()
    variance()
    constants()

