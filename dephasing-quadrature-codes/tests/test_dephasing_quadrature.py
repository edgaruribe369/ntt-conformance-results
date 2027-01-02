# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""High-precision optical dephasing checks using the physical cross kernels."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
from math import cos, sin, sqrt
import unittest


def dec(value):
    """Convert an exact rational weight into the active decimal precision."""
    value = Fraction(value)
    return Decimal(value.numerator) / Decimal(value.denominator)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def cross_kernel(left, right, variance):
    """Cross block in the occupied Fock bases after Gaussian phase noise."""
    left_nodes, left_weights = left
    right_nodes, right_weights = right
    return [[(dec(w) * dec(v)).sqrt()
             * (-variance * (n - m)**2 / 2).exp()
             for m, v in zip(right_nodes, right_weights)]
            for n, w in zip(left_nodes, left_weights)]


def trace_norm(block):
    """Singular-value sum by symmetric Jacobi rotations at high precision."""
    columns = list(zip(*block))
    gram = [[dot(a, b) for b in columns] for a in columns]
    size = len(gram)
    pairs = list(combinations(range(size), 2))
    for _ in range(2000):
        p, q = max(pairs, key=lambda pair: abs(gram[pair[0]][pair[1]]))
        off = gram[p][q]
        if abs(off) <= Decimal("1e-80"):
            return sum(gram[i][i].sqrt() for i in range(size))
        tau = (gram[q][q] - gram[p][p]) / (2 * off)
        tangent = (1 if tau >= 0 else -1) / (abs(tau) + (1 + tau*tau).sqrt())
        cosine = 1 / (1 + tangent*tangent).sqrt()
        sine = tangent * cosine
        gram[p][p] -= tangent * off
        gram[q][q] += tangent * off
        gram[p][q] = gram[q][p] = Decimal(0)
        for k in range(size):
            if k not in (p, q):
                a, b = gram[k][p], gram[k][q]
                gram[k][p] = gram[p][k] = cosine*a - sine*b
                gram[k][q] = gram[q][k] = sine*a + cosine*b
    raise ArithmeticError("Symmetric Jacobi iteration did not converge")


def polynomial_frame(word, variance):
    """Read syndrome coordinates after Gram--Schmidt on columns below rank."""
    nodes, weights = word
    factors = [dec(w).sqrt() * (-variance * n*n / 2).exp()
               for n, w in zip(nodes, weights)]
    frame = []
    for degree in range(len(nodes)):
        column = [factor*n**degree for n, factor in zip(nodes, factors)]
        for prior in frame:
            projection = dot(prior, column)
            column = [a - projection*b for a, b in zip(column, prior)]
        norm = dot(column, column).sqrt()
        frame.append([value / norm for value in column])
    return frame


def decimal_infidelity_interval(words, variance):
    """Lower by separate pairwise alignments, upper by one shared frame."""
    frames = [polynomial_frame(word, variance) for word in words]
    lower = upper = Decimal(0)
    for i, j in combinations(range(len(words)), 2):
        block = cross_kernel(words[i], words[j], variance)
        lower += 1 - trace_norm(block)
        aligned_trace = sum(
            dot(a, [dot(row, b) for row in block])
            for a, b in zip(frames[i], frames[j])
        )
        upper += 1 - aligned_trace
    scale = Decimal(2) / len(words)**2
    return scale * lower, scale * upper


def word(nodes, numerators, denominator):
    return nodes, tuple(Fraction(num, denominator) for num in numerators)


TWO_NODE = (
    word((0, 15), (1, 4), 5),
    word((6, 18), (1, 1), 2),
    word((9, 24), (4, 1), 5),
)
THREE_NODE = (
    word((0, 6, 9), (1, 105, 56), 162),
    word((4, 7, 10), (7, 40, 7), 54),
    word((5, 8, 14), (56, 105, 1), 162),
)
FOUR_NODE = (
    word((0, 15, 20, 30), (1, 512, 729, 8), 1250),
    word((6, 16, 21, 36), (8, 729, 512, 1), 1250),
)


class DephasingAsymptoticTests(unittest.TestCase):
    def test_optimal_qubit_from_trace_norm(self):
        four_node_coefficient = Fraction(6**8 * 4 * 49, 5 * 9 * 4 * 24)
        examples = (
            ((TWO_NODE[0], TWO_NODE[2]), Fraction(1458)),
            ((THREE_NODE[0], THREE_NODE[2]), Fraction(280, 3)),
            (FOUR_NODE, four_node_coefficient),
        )
        with localcontext() as ctx:
            ctx.prec = 100
            for words, expected in examples:
                rank = len(words[0][0])
                with self.subTest(rank=rank):
                    previous = None
                    for variance in (Decimal("1e-6"), Decimal("1e-7")):
                        lower, _ = decimal_infidelity_interval(words, variance)
                        error = abs(lower / variance**rank / dec(expected) - 1)
                        if previous is not None:
                            self.assertLess(error, previous)
                        previous = error
                    self.assertLess(error, Decimal("0.001"))

    def test_qutrit_shared_frame_reaches_pairwise_bound(self):
        with localcontext() as ctx:
            ctx.prec = 100
            for words, expected in ((TWO_NODE, Fraction(972)),
                                    (THREE_NODE, Fraction(560, 9))):
                rank = len(words[0][0])
                variance = Decimal("1e-7")
                lower, upper = decimal_infidelity_interval(words, variance)
                self.assertGreater(lower, 0)
                self.assertLessEqual(lower, upper)
                for bound in (lower, upper):
                    relative_error = abs(bound / variance**rank / dec(expected) - 1)
                    self.assertLess(relative_error, Decimal("0.001"))

    def test_binary_phase_exact_and_uniform_phase_leading(self):
        left = word((0, 2), (1, 3), 4)
        right = word((1, 3), (3, 1), 4)

        def fidelity(kernel, epsilon):
            block = [[sqrt(w*v) * kernel(epsilon*(n-m))
                      for m, v in zip(*right)] for n, w in zip(*left)]
            a, b = block[0]
            c, d = block[1]
            return (1 + sqrt(a*a + b*b + c*c + d*d + 2*abs(a*d-b*c))) / 2

        for epsilon in (0.03, 0.2, 0.7, 1.2):
            expected = (1 + sqrt(1-sin(epsilon)**6)) / 2
            self.assertAlmostEqual(fidelity(cos, epsilon), expected, places=14)

        def uniform_kernel(x):
            argument = sqrt(3)*x
            return sin(argument)/argument if argument else 1

        epsilon = 0.01
        scaled = (1-fidelity(uniform_kernel, epsilon))/epsilon**4
        self.assertAlmostEqual(scaled, 3/20, delta=0.0002)


if __name__ == "__main__":
    unittest.main()
