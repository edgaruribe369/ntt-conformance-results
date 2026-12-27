"""Partial trace helpers for local recovery checks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def cat(n, p):
    result = np.zeros(2**n)
    result[0], result[-1] = sqrt(1-p), sqrt(p)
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
