"""Check cover codewords and the polar decoders by full partial trace."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations

import numpy as np

from pair_trace import cat, check_pair


def matching_size(edges):
    """Exhaustive reference for these small layouts."""
    for size in range(len(edges), 0, -1):
        if any(len({i for edge in trial for i in edge}) == 2*size
               for trial in combinations(edges, size)):
            return size
    raise ValueError("A survivor graph must have an edge")


def check_layout(n, edges, cover, color, p, joint):
    nu = matching_size(edges)
    assert len(cover) == nu and all(set(e) & cover for e in edges)
    if color is not None:
        assert all(len(set(e) & color) == 1 for e in edges)
    beta = 1/np.sqrt(nu) if joint else (1. if nu == 1 else min(1., np.sqrt(nu)/(nu-1)))
    q = 1-p
    basis = 1 << np.arange(n-1, -1, -1)
    signal = np.zeros(2**n, complex)
    reference = cat(n, p)
    for i in cover:
        signal[basis[i]] = beta*np.sqrt(q/nu)
        sign = 1 if color is None or i in color else -1
        signal[-1-basis[i]] = sign*beta*np.sqrt(p/nu)
    bulk = np.sqrt(1-beta**2)
    if bulk:
        cut = cover if color is None else color
        mask = sum(basis[i] for i in cut)
        if joint and color is not None and min(len(color), n-len(color)) == 2:
            assert color == cover
            signal[mask] = bulk*np.sqrt(p)
            signal[-1-mask] = -bulk*np.sqrt(q)
        else:
            signal[mask] = bulk
    assert abs(np.linalg.norm(signal)-1) < 1e-12
    assert abs(np.vdot(reference, signal)) < 1e-12
    labels = np.arange(2**n).reshape((2,)*n)
    results = []
    for e in edges:
        indexed = np.moveaxis(labels,e,(0,1)).reshape(4,-1)
        covered = len(set(e) & cover)
        edge_crosses = color is not None or covered == 1
        pop = beta**2*covered/nu + bulk**2*edge_crosses
        eta = beta*np.sqrt(covered/nu if edge_crosses else 2*(p*p+q*q)/nu)
        fidelity, off, _ = check_pair(reference, signal, indexed, pop, eta)
        if joint:
            assert abs(off) < 1e-13
            curvature = 1+pop-2*eta
            fidelity = 1 if curvature < 1e-13 else (pop-eta**2)/curvature
        results.append(fidelity)
    optimum = nu/(2*nu-1) if joint else (2-(1-1/nu)*beta**2+2*beta/np.sqrt(nu))/4
    assert abs(min(results)-optimum) < 1e-12
    return len(edges)


def main():
    layout = [
        (4, ((0,1),(0,2),(0,3)), {0}, {0}),
        (4, ((0,1),(0,3),(2,1),(2,3)), {0,2}, {0,2}),
        (5, ((0,2),(0,3),(1,2),(1,3),(1,4)), {0,1}, {0,1}),
        (6, ((0,4),(0,5),(1,3),(2,3),(0,3)), {0,3}, {0,1,2}),
        (8, ((0,3),(1,3),(1,4),(2,4),(2,5),(0,6),(0,7)), {0,1,2}, {0,1,2}),
        (6, ((0,3),(1,4),(2,5),(0,4)), {0,2,4}, {0,1,2}),
        (8, tuple((i,(i+1)%8) for i in range(8)), {0,2,4,6}, {0,2,4,6}),
        (6, ((0,1),(1,2),(0,2),(0,3),(1,4),(2,5)), {0,1,2}, None),
    ]
    count = 0
    # The local polar formula assumes positive p. Its p=0 endpoint
    # allows extra decoders and is proved by a continuous choice.
    for n, edges, cover, color in layout:
        for p in (.03,.11,.3,.5):
            count += check_layout(n, edges, cover, color, p, False)
            if color is not None:
                count += check_layout(n, edges, cover, color, p, True)
    print(f"{count} graph/branch/objective checks on full pair marginals passed")


if __name__ == "__main__":
    main()
