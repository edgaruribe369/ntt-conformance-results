# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact moment and high-precision optical recovery checks for joint noise."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
from math import comb, factorial
import unittest


def word(nodes, numerators, denominator):
    return tuple(nodes), tuple(Fraction(n, denominator) for n in numerators)


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def binomial(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def loss_word(code_word, total, lost, first):
    """Keep the original n labels, since dephasing only sees differences."""
    nodes, weights = code_word
    nonzero = []
    for n, w in zip(nodes, weights):
        mass = w*binomial(n, first)*binomial(total-n, lost-first)
        if mass:
            nonzero.append((n, mass))
    return tuple(n for n, _ in nonzero), tuple(w for _, w in nonzero)


def monic_squared_norm(code_word, degree):
    """Project the monomial n**degree using an exact weighted inner product."""
    nodes, weights = code_word
    previous = []
    for step in range(degree + 1):
        values = [Fraction(n**step) for n in nodes]
        for basis, norm in previous:
            coefficient = sum(w*x*b for w, x, b in zip(weights, values, basis))/norm
            values = [x-coefficient*b for x, b in zip(values, basis)]
        norm = sum(w*x*x for w, x in zip(weights, values))
        if not norm:
            return Fraction(0)
        previous.append((values, norm))
    return norm


def variance(values):
    values = tuple(values)
    return (sum(x*x for x in values)/len(values)
            - (sum(values)/len(values))**2)


def dec(value):
    rational = Fraction(value)
    return Decimal(rational.numerator)/Decimal(rational.denominator)


def odd_coefficients(words, total):
    """Coefficients indexed by odd total loss, excluding the loss-rate powers."""
    rank = len(words[0][0])
    output = {}
    for lost in range(1, 2*rank, 2):
        residual_degree = (2*rank-1-lost)//2
        coefficient = Decimal(0)
        for first in range(lost+1):
            norms = [monic_squared_norm(loss_word(w, total, lost, first),
                                        residual_degree) for w in words]
            coefficient += variance(dec(value).sqrt() for value in norms)
        output[lost] = coefficient/factorial(residual_degree)
    return output


def dephasing_coefficient(words):
    rank = len(words[0][0])
    norm = monic_squared_norm(words[0], rank-1)
    highest_moments = [dot(weights, [n**(2*rank-1) for n in nodes])
                       for nodes, weights in words]
    return variance(highest_moments)/(norm*factorial(rank))


def cross_kernel(left, right, phase_variance):
    return [[(dec(w)*dec(v)).sqrt()*(-phase_variance*(n-m)**2/2).exp()
             for m, v in zip(*right)] for n, w in zip(*left)]


def trace_norm(block):
    """Diagonalize the smaller Gram matrix by symmetric Jacobi rotations."""
    if not block or not block[0]:
        return Decimal(0)
    size = min(len(block), len(block[0]))
    vectors = block if len(block) == size else list(zip(*block))
    gram = [[dot(a, b) for b in vectors] for a in vectors]
    if size == 1:
        return gram[0][0].sqrt()
    pairs = list(combinations(range(size), 2))
    for _ in range(2000):
        i, j = max(pairs, key=lambda pair: abs(gram[pair[0]][pair[1]]))
        off = gram[i][j]
        if abs(off) <= Decimal("1e-85"):
            return sum(max(Decimal(0), gram[k][k]).sqrt() for k in range(size))
        tau = (gram[j][j]-gram[i][i])/(2*off)
        tangent = (1 if tau >= 0 else -1)/(abs(tau)+(1+tau*tau).sqrt())
        cosine = 1/(1+tangent*tangent).sqrt()
        sine = tangent*cosine
        gram[i][i] -= tangent*off
        gram[j][j] += tangent*off
        gram[i][j] = gram[j][i] = Decimal(0)
        for k in range(size):
            if k not in (i, j):
                a, b = gram[k][i], gram[k][j]
                gram[k][i] = gram[i][k] = cosine*a-sine*b
                gram[k][j] = gram[j][k] = sine*a+cosine*b
    raise ArithmeticError("Jacobi rotations did not converge")


def common_frame(code_word, phase_variance):
    """Physical frame from the first columns of the coherent-state dilation."""
    nodes, weights = code_word
    factors = [dec(w).sqrt()*(-phase_variance*n*n/2).exp()
               for n, w in zip(nodes, weights)]
    frame = []
    for degree in range(len(nodes)):
        column = [a*n**degree for a, n in zip(factors, nodes)]
        for prior in frame:
            projection = dot(prior, column)
            column = [a-projection*b for a, b in zip(column, prior)]
        norm = dot(column, column).sqrt()
        frame.append([a/norm for a in column])
    return frame


def flagged_bounds(words, phase_variance):
    """Pairwise optimal lower bound, and a single recovery upper bound."""
    frames = [common_frame(w, phase_variance) for w in words]
    lower = upper = Decimal(0)
    for i, j in combinations(range(len(words)), 2):
        trace_sum = dec(sum(words[i][1])+sum(words[j][1]))
        kernel = cross_kernel(words[i], words[j], phase_variance)
        overlap = sum(dot(a, [dot(row, b) for row in kernel])
                      for a, b in zip(frames[i], frames[j]))
        lower += trace_sum-2*trace_norm(kernel)
        upper += trace_sum-2*overlap
    return lower/len(words)**2, upper/len(words)**2


def joint_bounds(words, total, epsilon, rate, exponent):
    """Bound full loss/dephasing infidelity using all distinguishable sectors."""
    loss = rate*epsilon**exponent
    rank = len(words[0][0])
    cutoff = rank if exponent == 2 else 2*rank-1
    nodes = sorted(n for w in words for n in w[0])
    if any(j-i <= cutoff for i, j in zip(nodes, nodes[1:])):
        raise ValueError("Loss patterns are not separated through the cutoff")
    lower = upper = Decimal(0)
    for lost in range(cutoff+1):
        factor = (1-loss)**(total-lost)*loss**lost
        for first in range(lost+1):
            branch = [loss_word(w, total, lost, first) for w in words]
            lo, hi = flagged_bounds(branch, epsilon*epsilon)
            lower += factor*lo
            upper += factor*hi
    upper += sum(Decimal(comb(total, q))*(1-loss)**(total-q)*loss**q
                 for q in range(cutoff+1, total+1))
    return lower, upper


BINOMIAL_QUBIT = (
    word((0, 8), (1, 3), 4),
    word((4, 12), (3, 1), 4),
)
QUADRATURE_QUTRIT = (
    word((0, 36, 54), (1, 105, 56), 162),
    word((24, 42, 60), (7, 40, 7), 54),
    word((30, 48, 84), (56, 105, 1), 162),
)


class JointLossDephasingTests(unittest.TestCase):
    def test_asymptotics_from_optimality_bounds(self):
        with localcontext() as ctx:
            ctx.prec = 105
            rate = Decimal("0.4")
            for words, total in ((BINOMIAL_QUBIT, 12), (QUADRATURE_QUTRIT, 84)):
                rank = len(words[0][0])
                contributions = odd_coefficients(words, total)
                self.assertTrue(all(value > 0 for value in contributions.values()))
                for exponent in (1, 2):
                    with self.subTest(rank=rank, loss_exponent=exponent):
                        if exponent == 1:
                            order = 2*rank-1
                            predicted = sum(rate**q*c for q,c in contributions.items())
                        else:
                            order = 2*rank
                            predicted = dec(dephasing_coefficient(words))+rate*contributions[1]
                        epsilon = Decimal("1e-7")
                        lower, upper = joint_bounds(words, total, epsilon, rate, exponent)
                        self.assertLessEqual(lower, upper)
                        for bound in (lower, upper):
                            self.assertLess(abs(bound/epsilon**order/predicted-1),
                                            Decimal("0.002"))

    def test_balanced_scaling_at_original_occupation_pitch(self):
        qubit = tuple((tuple(3*n//4 for n in nodes), weights)
                      for nodes, weights in BINOMIAL_QUBIT)
        qutrit = tuple((tuple(5*n//6 for n in nodes), weights)
                       for nodes, weights in QUADRATURE_QUTRIT)
        with localcontext() as ctx:
            ctx.prec = 105
            rate, epsilon = Decimal("0.4"), Decimal("1e-7")
            for words, total in ((qubit, 9), (qutrit, 70)):
                order = 2*len(words[0][0])
                predicted = (dec(dephasing_coefficient(words))
                             + rate*odd_coefficients(words, total)[1])
                lower, upper = joint_bounds(words, total, epsilon, rate, 2)
                self.assertLessEqual(lower, upper)
                for bound in (lower, upper):
                    self.assertLess(abs(bound/epsilon**order/predicted-1),
                                    Decimal("0.002"))

    def test_other_power_law_windows(self):
        with localcontext() as ctx:
            ctx.prec = 105
            epsilon, rate = Decimal("1e-10"), Decimal("0.4")
            terms = odd_coefficients(BINOMIAL_QUBIT, 12)
            for exponent, power, predicted in (
                (Decimal("0.5"), Decimal("1.5"), rate**3 * terms[3]),
                (Decimal("1.5"), Decimal("3.5"), rate * terms[1]),
                (Decimal(3), Decimal(4), dec(dephasing_coefficient(BINOMIAL_QUBIT))),
            ):
                with self.subTest(exponent=exponent):
                    lo, hi = joint_bounds(BINOMIAL_QUBIT, 12, epsilon, rate, exponent)
                    self.assertLessEqual(lo, hi)
                    for bound in (lo, hi):
                        self.assertLess(abs(bound/epsilon**power/predicted-1),
                                        Decimal("0.003"))

    def test_exact_qubit_branch_norms(self):
        q1 = [[monic_squared_norm(loss_word(w, 12, 1, first), 1)
               for w in BINOMIAL_QUBIT] for first in range(2)]
        q3 = [[monic_squared_norm(loss_word(w, 12, 3, first), 0)
               for w in BINOMIAL_QUBIT] for first in range(4)]
        self.assertEqual(q1, [[96, 0], [0, 96]])
        self.assertEqual(q3, [[58, 42], [36, 84], [84, 36], [42, 58]])
        self.assertEqual(dephasing_coefficient(BINOMIAL_QUBIT), Fraction(96))


if __name__ == "__main__":
    unittest.main()
