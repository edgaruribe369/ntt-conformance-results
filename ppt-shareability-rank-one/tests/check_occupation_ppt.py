# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Compare the higher-copy A-PPT occupation blocks to exact full matrices."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

from check_ppt_extensions import positive, zero_matrix


def histograms(strings, dimension):
    groups = defaultdict(list)
    for string in strings:
        groups[tuple(string.count(i) for i in range(dimension))].append(string)
    return groups


def cases(d, k, signal, receivers, unmatched_scale):
    labels = range(d)
    companion = histograms(product(labels, repeat=k-1), d)
    full = histograms(product(labels, repeat=k), d)
    q = {
        n: len(strings) * prod(receivers[i]**n[i] for i in labels)
        for n, strings in companion.items()
    }
    assert sum(q.values()) == 1
    weights = {
        (i, h): unmatched_scale * signal[i]**2 / receivers[i]
                * len(strings) * prod(receivers[j]**h[j] for j in labels)
        for i in labels for h, strings in full.items() if h[i] == 0
    }

    # Directly fill each sector in the ordered computational basis.
    strings = list(product(labels, repeat=k+1))
    index = {word: i for i, word in enumerate(strings)}
    matrix = zero_matrix(len(strings))
    for n, prob in q.items():
        entries = []
        for i in labels:
            h = list(n)
            h[i] += 1
            entries.extend((index[(i, *word)], signal[i]) for word in full[tuple(h)])
        for (a, sa), (b, sb) in product(entries, repeat=2):
            matrix[a][b] = prob * sa * sb / len(companion[n])
    for (i, h), weight in weights.items():
        for a, b in product(full[h], repeat=2):
            matrix[index[(i, *a)]][index[(i, *b)]] = weight / len(full[h])
    tabulated = zero_matrix(len(strings))
    for i, j in product(range(len(strings)), repeat=2):
        a, b = strings[i], strings[j]
        tabulated[i][j] = matrix[index[(b[0], *a[1:])]][index[(a[0], *b[1:])]]

    # Diagonal congruence by sqrt(r_i) keeps the reduced test rational.
    reduced_pass = True
    for r in histograms(product(labels, repeat=k+1), d):
        support = [i for i in labels if r[i]]
        block = zero_matrix(len(support))
        for u, i in enumerate(support):
            for v, j in enumerate(support):
                occupation = list(r)
                occupation[i] -= 1
                occupation[j] -= 1
                if i != j:
                    block[u][v] = k * signal[i] * signal[j] * q[tuple(occupation)]
                elif r[i] == 1:
                    h = list(r)
                    h[i] -= 1
                    block[u][u] = weights[i, tuple(h)]
                else:
                    block[u][u] = k * r[i] * signal[i]**2 * q[tuple(occupation)] / (r[i]-1)
        reduced_pass = reduced_pass and positive(block)
    assert reduced_pass == positive(tabulated)
    return reduced_pass


if __name__ == "__main__":
    count = 0
    for dimension, copies in ((2, 2), (2, 3), (2, 4), (3, 2), (3, 3)):
        signal = [F(i+1) for i in range(dimension)]
        receivers = [F(i+1, sum(range(1, dimension+1))) for i in range(dimension)]
        assert cases(dimension, copies, signal, receivers, F(1))
        assert not cases(dimension, copies, signal, receivers, F(1, 2))
        count += 2
    print(f"Occupation A-PPT blocks match the full rational matrix in {count} cases.")
