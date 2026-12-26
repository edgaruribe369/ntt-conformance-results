"""Tensor checks of a marked-site projection bound for survivor masks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import reduce
from itertools import combinations

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def product(factors):
    return reduce(np.kron, factors, np.ones(1))


def column_basis(matrix, complement=False):
    u, singular_values, _ = np.linalg.svd(matrix, full_matrices=True)
    rank = np.count_nonzero(singular_values > 1e-12)
    return u[:, rank:] if complement else u[:, :rank]


def response_projector(cosines, mask):
    """Project onto local complement tensored with exterior support."""
    n = len(cosines)
    mask = sorted(mask)
    outside = [site for site in range(n) if site not in mask]
    a = np.tile([1., 0.], (n, 1))
    b = np.column_stack([cosines, np.sqrt(1-cosines**2)])
    support = np.column_stack([product(branch[mask]) for branch in (a, b)])
    exterior = np.column_stack([product(branch[outside]) for branch in (a, b)])
    columns = np.kron(column_basis(support, True), column_basis(exterior))
    order = mask + outside
    transpose = [order.index(site) for site in range(n)] + [n]
    frame = columns.reshape([2]*n + [columns.shape[1]]).transpose(transpose)
    frame = frame.reshape(2**n, columns.shape[1])
    return frame @ frame.T


def nested_traces(masks, marked=0):
    incident = [mask for mask in masks if marked in mask]
    for mask in masks:
        if marked not in mask:
            traces = [mask & other for other in incident]
            if any(not (a <= b or b <= a) for a,b in combinations(traces,2)):
                return False
    return True


def coordinate_intersections(masks, n, marked=0):
    others = [i for i in range(n) if i != marked]
    for length in range(1, n):
        for group in combinations(others, length):
            sites = frozenset(group)
            family = [mask for mask in masks
                      if ((marked in mask and mask & sites)
                          or (marked not in mask and sites <= mask))]
            if family and not set.intersection(*map(set,family)):
                return False
    return True


def normalized_weights(masks, n, raw):
    degrees = np.zeros(n)
    for mask, weight in zip(masks, raw):
        degrees[list(mask)] += weight
    return raw / np.max(degrees)


def check_projectors():
    cases = [
        (6, True, [(0,), (0,1), (0,1,2), (0,1,2,3,4), (1,3,5), (2,4,5), (1,2,5)]),
        (7, True, [(0,), (0,1,2,3), (0,1,2,4), (0,1,2,5),
                   (1,2,6), (1,3,6), (2,4,6), (1,5,6), (1,2,3,6)]),
        (7, True, [(0,1,2), (0,3,4), (0,5,6), (1,2), (3,4), (5,6), (1,), (6,)]),
        (6, True, [(0,), (0,1,2,3,4,5), (1,2,3), (2,3,4,5), (1,4)]),
        (5, False, [(0,1,2), (0,1,3), (1,2,3,4), (1,2,4), (1,3,4)]),
        (5, False, [(0,1,3), (0,2,3), (1,2,3), (1,4)]),
    ]
    rng = np.random.default_rng(12262026)
    count = 0
    for n, predicted_nested, raw_masks in cases:
        masks = list(map(frozenset, raw_masks))
        require(nested_traces(masks) == predicted_nested, "Unexpected trace condition")
        require(coordinate_intersections(masks, n), "Missing common site")
        for _ in range(24):
            cosines = np.r_[0., rng.uniform(0.01, 0.98, n-1)]
            cosines[rng.random(n) < 0.2] = 0
            projectors = np.stack([response_projector(cosines, mask) for mask in masks])
            for raw in (np.ones(len(masks)), rng.uniform(0.01, 1, len(masks))):
                weights = normalized_weights(masks, n, raw)
                spectral = np.linalg.eigvalsh(np.tensordot(weights, projectors, axes=1))[-1]
                require(spectral <= 1+3e-12, "Weighted projector estimate failed")
                count += 1
    print(f"{count} marked hypergraph projector checks passed")


def check_embedded_triangle():
    """Check the enlarged-mask counterexample with exact arithmetic."""
    from sympy import Matrix, Rational, eye, kronecker_product, simplify, sqrt

    c, s = Rational(3, 5), Rational(4, 5)
    spectator = Rational(99, 100)
    zero, one = Matrix([1, 0]), Matrix([0, 1])
    b, b_perp = Matrix([c, s]), Matrix([s, -c])
    kron = kronecker_product
    p = Matrix.hstack(kron(zero, zero), kron(one, b))
    q = Matrix.hstack(kron(zero, one), kron(one, b_perp))
    p12 = Matrix.hstack(kron(zero, zero),
                        Matrix([0, c*s, c*s, s*s])/sqrt(1-c**4))
    q12 = Matrix.hstack(Matrix([0, s*s, s*s, -2*c*s])/sqrt(2*(1-c**4)),
                        Matrix([0, 1, -1, 0])/sqrt(2))
    left = q*Matrix([[s, c], [c, -s]])*p.T
    right = q*Matrix([[-s, -c], [c, -s]])*p.T
    other = q12*Matrix([[0, -1], [-1, 0]])*p12.T
    swap = Matrix(8, 8, lambda i,j: int(j == 4*(i//4)+2*(i%2)+(i//2)%2))
    response = kron(left, eye(2))+swap*kron(right, eye(2))*swap+kron(eye(2), other)
    a_branch = (Rational(12,13)*response*kron(zero, zero, zero)).applyfunc(simplify)
    b_branch = (Rational(5,13)*response*kron(one, b, b)).applyfunc(simplify)
    spectator_branch = Matrix([spectator, sqrt(1-spectator**2)])
    vector = kron(a_branch, zero, zero)+kron(b_branch, spectator_branch, spectator_branch)
    score = simplify(vector.dot(vector)).expand()
    require(simplify(score - a_branch.dot(a_branch)-b_branch.dot(b_branch)
                         -2*spectator**2*a_branch.dot(b_branch)) == 0,
            "Spectator overlap calculation failed")
    exact_lower_bound = score.subs(sqrt(2), Rational(141,100))
    require(exact_lower_bound > 6 and score.coeff(sqrt(2)) > 0,
            "Counterexample score not certified above six")
    masks = list(map(frozenset, [(0,1,3), (0,2,4), (1,2,3,4)]))
    require(not nested_traces(masks) and not coordinate_intersections(masks,5),
            "Counterexample masks satisfy a forbidden condition")
    projections = [response_projector(np.array([0.,.6,.6,.99,.99]),mask) for mask in masks]
    require(np.linalg.eigvalsh(sum(projections)/2)[-1] > 1.0001,
            "Projector obstruction did not reproduce")
    print(f"Exact physical three-mask score squared before division by 9 is {score}")
    print(f"Three enlarged masks yield amplitude {float(sqrt(score)/3):.12f} > sqrt(2/3)")


if __name__ == "__main__":
    check_projectors()
    check_embedded_triangle()
