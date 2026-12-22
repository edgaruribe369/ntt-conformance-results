# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Fixed top-1 examples encoding all 64 labelled graphs on four vertices."""
from itertools import combinations, product
import unittest

from router import BITS, feasible


def edge_boxes():
    edges = list(combinations(range(4), 2))
    matrix = [[(1/32 if i == u else -1/32 if i == v else -1/4)
               for u, v in edges] + [1/4 if i == 0 else -1/4, 0] for i in range(4)]
    # A seventh, always-safe box keeps the empty graph well defined.
    boxes = [dict(weights=matrix, selected=[u],
                  box=[(int(t == j), int(t == j)) for t in range(8)])
             for j, (u, _) in enumerate(edges+[(0, 0)])]
    return edges, boxes


class CommonTests(unittest.TestCase):
    def test_vertex_cover(self):
        edges, boxes = edge_boxes()
        for mask in range(64):
            indices = [i for i in range(6) if mask & (1 << i)]
            cases = [boxes[i] for i in indices] + boxes[-1:]
            opt = 1000
            for bits in product(BITS, repeat=4):
                covers = all(max(bits[u], bits[v]) >= 8 for u, v in
                             (edges[i] for i in indices))
                self.assertEqual(all(feasible(c, bits) for c in cases), covers)
                if covers:
                    opt = min(opt, sum(bits))  # d=8, one payload byte per row bit
            cover_size = min(len(chosen) for k in range(5)
                             for chosen in combinations(range(4), k)
                             if all(edges[i][0] in chosen or edges[i][1] in chosen
                                    for i in indices))
            self.assertEqual(opt, 16 + 4*cover_size)


if __name__ == "__main__":
    unittest.main()
