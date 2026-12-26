"""Direct tensor checks for weighted survivor graphs."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import reduce

import numpy as np


def tensor(vectors):
    return reduce(np.kron, vectors, np.ones(1))


def support_projectors(cosines, edges):
    """Build the actual response-space projectors in site order."""
    sites = len(cosines)
    a = np.tile([1.0, 0.0], (sites, 1))
    b = np.column_stack([cosines, np.sqrt(1 - cosines**2)])
    result = []
    for left, right in edges:
        outside = [j for j in range(sites) if j not in (left, right)]
        pair = np.column_stack(
            [tensor(branch[[left, right]]) for branch in (a, b)]
        )
        pair_frame = np.linalg.svd(pair, full_matrices=True)[0][:, 2:]
        exterior = np.column_stack([tensor(branch[outside]) for branch in (a, b)])
        exterior_frame = np.linalg.qr(exterior)[0]
        order = [left, right, *outside]
        permutation = [order.index(j) for j in range(sites)]
        frame = np.kron(pair_frame, exterior_frame).reshape([2] * sites + [4])
        frame = frame.transpose([*permutation, sites]).reshape(2**sites, 4)
        result.append(frame @ frame.T)
    return np.array(result)


def degree_weights(edges, raw, sites):
    degrees = np.zeros(sites)
    for (left, right), weight in zip(edges, raw):
        degrees[left] += weight
        degrees[right] += weight
    return raw / max(degrees)


def verify_triangle_encoder():
    """Check the physical triangle witness in exact arithmetic."""
    from sympy import Matrix, Rational, eye, kronecker_product, simplify, sqrt

    c = Rational(3, 5)
    s = Rational(4, 5)
    zero = Matrix([1, 0])
    one = Matrix([0, 1])
    b = Matrix([c, s])
    b_perp = Matrix([s, -c])
    kron = kronecker_product
    marked_support = Matrix.hstack(kron(zero, zero), kron(one, b))
    marked_complement = Matrix.hstack(kron(zero, one), kron(one, b_perp))
    other_support = Matrix.hstack(
        kron(zero, zero), Matrix([0, c*s, c*s, s*s]) / sqrt(1-c**4)
    )
    other_complement = Matrix.hstack(
        Matrix([0, s*s, s*s, -2*c*s]) / sqrt(2*(1-c**4)),
        Matrix([0, 1, -1, 0]) / sqrt(2),
    )
    transforms = [
        (marked_support, marked_complement, Matrix([[s, c], [c, -s]])),
        (marked_support, marked_complement, Matrix([[-s, -c], [c, -s]])),
        (other_support, other_complement, Matrix([[0, -1], [-1, 0]])),
    ]
    maps = []
    for support, complement, rotation in transforms:
        frame = Matrix.hstack(support, complement)
        if simplify(frame.T * frame) != eye(4) or rotation.T * rotation != eye(2):
            raise ArithmeticError("Triangle witness has invalid local maps")
        maps.append(complement * rotation * support.T)
    swap = Matrix(8, 8, lambda i, j: int(j == 4*(i//4) + 2*(i%2) + (i//2)%2))
    response = kron(maps[0], eye(2)) + swap*kron(maps[1], eye(2))*swap + kron(eye(2), maps[2])
    anchor = (12*kron(zero, zero, zero) + 5*kron(one, b, b)) / 13
    vector = response * anchor
    expected = (204280*sqrt(2) + 351147) / 105625
    if simplify(vector.dot(vector) - expected) != 0 or simplify(anchor.dot(vector)) != 0:
        raise ArithmeticError("Triangle witness score failed")
    lower_sqrt2 = Rational(141, 100)
    if not (lower_sqrt2**2 < 2 and expected.subs(sqrt(2), lower_sqrt2) > 6):
        raise ArithmeticError("Triangle witness did not exceed 6")
    print("Exact physical triangle score exceeds 6")

def main():
    rng = np.random.default_rng(5206)
    cases = (
        (5, [(0, 1), (0, 2), (0, 3), (0, 4)]),
        (6, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 5), (4, 5)]),
        (6, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 4),
             (3, 5), (4, 5)]),
        (6, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (2, 5), (3, 5), (4, 5)]),
        (7, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 5), (3, 6),
             (4, 5), (5, 6), (4, 6)]),
        (7, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (2, 5), (3, 6),
             (4, 6), (5, 6)]),
    )
    comparisons = 0
    for sites, edges in cases:
        for _ in range(20):
            cosines = np.r_[0.0, rng.uniform(0.05, 0.98, sites - 1)]
            projections = support_projectors(cosines, edges)
            for weights in (np.ones(len(edges)), rng.uniform(0, 1, len(edges))):
                t = degree_weights(edges, weights, sites)
                score = np.linalg.eigvalsh(np.tensordot(t, projections, axes=1))[-1]
                if score > 1 + 1e-12:
                    raise ArithmeticError("Weighted graph certificate failed")
                comparisons += 1
    print(f"{comparisons} weighted graph projector checks passed")

    triangle = support_projectors(np.array([0.0, 0.6, 0.6]), [(0, 1), (1, 2), (0, 2)])
    observed = float(np.sum(triangle[:, 3, 3]) / 2)
    expected = 1 + 9 / 34
    if abs(observed - expected) > 1e-12:
        raise ArithmeticError("Triangle witness failed")
    print(f"Triangle relaxation witness gives {observed:.12f} > 1")


if __name__ == "__main__":
    main()
    verify_triangle_encoder()
