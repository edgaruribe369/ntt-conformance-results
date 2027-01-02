# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact Jacobi, rational-orbit, and fixed-photon loss checks."""

from fractions import Fraction as F
from functools import reduce
from math import comb, gcd, prod
import unittest


IDENTITY = (1, 0, 0, 1)
GENERATORS = {
    4: (1, -1, 1, 1),
    6: (0, -1, 3, 3),
}


def multiply(left, right):
    """Multiply projective matrices and remove their common integer factor."""
    a, b, c, d = left
    e, f, g, h = right
    entries = (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)
    factor = reduce(gcd, entries)
    if next(value for value in entries if value) < 0:
        factor = -factor
    return tuple(value // factor for value in entries)


def powers(generator, order):
    matrices = [IDENTITY]
    for _ in range(order):
        matrices.append(multiply(matrices[-1], generator))
    if matrices[-1] != IDENTITY or IDENTITY in matrices[1:-1]:
        raise ValueError("Unexpected projective order")
    return matrices[:-1]


def orbit(matrices, x):
    return tuple(sorted((a*x + b) / (c*x + d) for a, b, c, d in matrices))


def derivative_weights(matrices, x, order):
    """Independently compute weights from inverse fractional-linear slopes."""
    raw = {
        (a*x + b) / (c*x + d): (c*x + d)**(2*order - 2) / (a*d - b*c)**(order - 1)
        for a, b, c, d in matrices
    }
    normalizer = sum(raw.values())
    return tuple(raw[node] / normalizer for node in sorted(raw))


def orbit_sum_data(matrices):
    """Read the poles and magnitudes of negative residues from the matrices."""
    terms = [(F(-d, c), F(a*d - b*c, c*c), F(a, c))
             for a, b, c, d in matrices[1:]]
    poles, residues, constants = zip(*sorted(terms))
    return poles, residues, sum(constants)


def pole_jacobi(poles, residues):
    """Compute the diagonal and squared off-diagonal by monic recurrence."""
    previous_values = [F(0)] * len(poles)
    values = [F(1)] * len(poles)
    previous_norm = None
    diagonal, squared_couplings = [], []
    for _ in poles:
        weighted_square = [w*y*y for w, y in zip(residues, values)]
        norm = sum(weighted_square)
        center = sum(x*w for x, w in zip(poles, weighted_square)) / norm
        coupling = norm / previous_norm if previous_norm else F(0)
        diagonal.append(center)
        if previous_norm is not None:
            squared_couplings.append(coupling)
        previous_values, values = values, [
            (x - center)*y - coupling*z
            for x, y, z in zip(poles, values, previous_values)
        ]
        previous_norm = norm
    if any(values):
        raise ValueError("Pole polynomial must vanish on the pole support")
    return diagonal, squared_couplings


def eigenweights(nodes, diagonal, squared_couplings):
    """Use the squared norm of a continuant eigenvector with first entry 1."""
    weights = []
    for x in nodes:
        norm = F(1)
        previous, current = F(0), F(1)
        coupling_product = F(1)
        for j, center in enumerate(diagonal):
            coupling = squared_couplings[j-1] if j else F(0)
            previous, current = current, (x - center)*current - coupling*previous
            if j < len(squared_couplings):
                coupling_product *= squared_couplings[j]
                norm += current**2 / coupling_product
        if current:
            raise ValueError("Orbit node is not a root of the Jacobi polynomial")
        weights.append(1 / norm)
    return tuple(weights)


def jacobi_endpoint_moments(diagonal, squared_couplings, order):
    """Use a diagonally similar rational tridiagonal matrix, avoiding roots."""
    state = [F(1)] + [F(0)] * (len(diagonal) - 1)
    moments = []
    for _ in range(order + 1):
        moments.append(state[0])
        state = [
            diagonal[i]*state[i]
            + (squared_couplings[i-1]*state[i-1] if i > 0 else 0)
            + (state[i+1] if i + 1 < len(state) else 0)
            for i in range(len(state))
        ]
    return tuple(moments)


def evaluate_words(order, representatives, scale, shift):
    matrices = powers(GENERATORS[order], order)
    poles, residues, alpha = orbit_sum_data(matrices)
    diagonal, squared_couplings = pole_jacobi(poles, residues)
    # Attach the new endpoint at the pole measure's e_0, and read moments
    # from the opposite endpoint. Reverse the original Jacobi ordering first.
    diagonal.reverse()
    squared_couplings.reverse()
    squared_couplings.append(sum(residues))
    words, spectral, parameters = [], [], []
    for representative in representatives:
        nodes = orbit(matrices, representative)
        t = sum(nodes)
        weights = eigenweights(nodes, [*diagonal, t - alpha], squared_couplings)
        if weights != derivative_weights(matrices, representative, order):
            raise ValueError("Jacobi and fractional-linear weights disagree")
        normalizer = sum(1 / (b * prod((a - c)**2 for c in poles if a != c))
                         for a, b in zip(poles, residues))
        partial_fraction = tuple(
            1 / (normalizer * prod(x - a for a in poles)
                 * prod(x - y for y in nodes if y != x)) for x in nodes
        )
        if weights != partial_fraction:
            raise ValueError("Residue-form and Jacobi weights disagree")
        occupations = tuple(scale*x + shift for x in nodes)
        if any(n.denominator != 1 for n in occupations):
            raise ValueError("Nonintegral photon occupation")
        words.append((tuple(int(n) for n in occupations), weights))
        reconstructed = tuple(sum(w*x**j for x, w in zip(nodes, weights))
                              for j in range(2*order))
        matrix = jacobi_endpoint_moments(
            [*diagonal, t - alpha], squared_couplings, 2*order - 1
        )
        if reconstructed != matrix:
            raise ValueError("Quadrature and Jacobi moments disagree")
        spectral.append(reconstructed)
        parameters.append(t)
    return words, spectral, parameters, prod(squared_couplings)


def check_loss_products(test, words, total_photons, order):
    """Check complete loss-image orthogonality and exact norms."""
    occupied = set()
    for lost in range(order + 1):
        probabilities = [F(0)] * len(words)
        for first_loss in range(lost + 1):
            second_loss = lost - first_loss
            norms = []
            for j, (nodes, weights) in enumerate(words):
                output = {(n - first_loss, total_photons - n - second_loss)
                          for n in nodes
                          if n >= first_loss and total_photons - n >= second_loss}
                test.assertFalse(occupied & output)
                occupied.update(output)
                norm = sum(w * comb(n, first_loss) * comb(total_photons - n, second_loss)
                           for n, w in zip(nodes, weights)
                           if n >= first_loss and total_photons - n >= second_loss)
                norms.append(norm)
                probabilities[j] += norm
            test.assertEqual(norms, [norms[0]] * len(words))
        test.assertEqual(probabilities, [comb(total_photons, lost)] * len(words))


class MobiusLossTests(unittest.TestCase):
    def check_construction(self, order, representatives, scale, shift, expected):
        words, moments, parameters, kappa = evaluate_words(
            order, representatives, scale, shift
        )
        self.assertEqual([nodes for nodes, _ in words], expected)
        for _, weights in words:
            self.assertEqual(sum(weights), 1)
            self.assertTrue(all(w > 0 for w in weights))
        self.assertTrue(all(sample[:-1] == moments[0][:-1] for sample in moments))
        for sample, t in zip(moments[1:], parameters[1:]):
            self.assertEqual(sample[-1] - moments[0][-1], kappa * (t - parameters[0]))
        check_loss_products(self, words, max(max(nodes) for nodes, _ in words),
                            2*order - 2)

    def test_order_four_qutrit(self):
        self.check_construction(4, (F(2), F(3), F(5)), 60, 180, [
            (0, 150, 200, 300), (60, 160, 210, 360), (90, 168, 220, 480)
        ])

    def test_order_six_qubit(self):
        self.check_construction(6, (F(1, 3), F(1)), 360, 720, [
            (0, 420, 504, 560, 630, 840), (240, 450, 520, 576, 660, 1080)
        ])

    def test_maximum_reduced_denominators(self):
        for order, matrices in ((r, powers(g, r)) for r, g in GENERATORS.items()):
            for a in range(1, 22):
                for b in range(1, 22):
                    if gcd(a, b) != 1 or (order == 4 and a <= b):
                        continue
                    if order == 4:
                        bound = a if a % 2 and b % 2 else a+b
                    else:
                        bound = 3*a+2*b if b % 3 == 0 else 6*a+3*b
                    self.assertEqual(max(n.denominator for n in orbit(matrices, F(a,b))),
                                     bound)

    def test_conjugated_sextic_denominators(self):
        original = powers(GENERATORS[6], 6)
        conjugate = powers((1, -1, 1, 2), 6)
        for a in range(2, 27):
            for b in range(1, a):
                if gcd(a, b) != 1:
                    continue
                seed = F(a, b)
                nodes = orbit(conjugate, seed)
                self.assertEqual(nodes,
                                 tuple(3*x+1 for x in orbit(original, (seed-1)/3)))
                expected = a+b if (a-b) % 3 == 0 else 2*a+b
                self.assertEqual(max(n.denominator for n in nodes), expected)

    def test_worked_quartic_and_distinguishing_loss(self):
        words, _, parameters, kappa = evaluate_words(4, (F(2), F(3)), 42, 126)
        self.assertEqual([nodes for nodes, _ in words],
                         [(0, 105, 140, 210), (42, 112, 147, 252)])
        self.assertEqual(words[0][1], tuple(F(i, 1250) for i in (1, 512, 729, 8)))
        self.assertEqual(words[1][1], words[0][1][::-1])
        check_loss_products(self, words, 252, 6)
        seven = [sum(w * comb(n, 7) for n, w in zip(nodes, weights))
                 for nodes, weights in words]
        self.assertEqual(seven[1] - seven[0],
                         kappa * (parameters[1] - parameters[0]) * F(42**7, 5040))


if __name__ == "__main__":
    unittest.main()
