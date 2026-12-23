"""A finite illustration of the List 1-2-3 question in crypto-notes, note 214.

The 64 labelled simple graphs use vertices 0..3. Bits 0..5 select the edges
01, 02, 03, 12, 13, 23, respectively. The uniform policy assigns (1, 2, 3)
to every present edge. The varying policy assigns (-i, 0, i) to edge number
i = 1..6 in this fixed ordering, regardless of which other edges are present.
The integer 0 is a legal weight in this second policy. It does not remove an edge.

Each policy visits 4**6 = 4096 graph/weighting pairs (for each pair of
vertices, absent or one of three weights). These finite examples cannot
establish a statement about arbitrary graphs or arbitrary real lists.
"""

from itertools import combinations, product
import unittest


VERTICES = tuple(range(4))
EDGES = tuple(combinations(VERTICES, 2))
UNIFORM = {e: (1, 2, 3) for e in EDGES}
VARYING = {e: (-i, 0, i) for i, e in enumerate(EDGES, start=1)}


def has_isolated_edge(edges):
    degrees = [sum(v in edge for edge in edges) for v in VERTICES]
    return any(degrees[a] == degrees[b] == 1 for a, b in edges)


def witnesses(edges, lists):
    """Visit every assignment and yield each candidate passing the sum test."""
    for weights in product(*(lists[e] for e in edges)):
        totals = [0] * len(VERTICES)
        for (u, v), weight in zip(edges, weights, strict=True):
            totals[u] += weight
            totals[v] += weight
        if all(totals[u] != totals[v] for u, v in edges):
            yield dict(zip(edges, weights, strict=True))


def verify(edges, lists, candidate):
    """Recheck coverage, list membership and vertex sums by direct incidence."""
    if set(candidate) != set(edges) or any(candidate[e] not in lists[e] for e in edges):
        return False
    sums = {v: sum(w for e, w in candidate.items() if v in e) for v in VERTICES}
    return all(sums[u] != sums[v] for u, v in edges)


class GraphExamples(unittest.TestCase):
    def test_empty_graph(self):
        for policy in (UNIFORM, VARYING):
            self.assertEqual(list(witnesses((), policy)), [{}])
            self.assertTrue(verify((), policy, {}))

    def test_isolated_edge_component(self):
        # Its two endpoints see exactly the same single weight.
        for edges in (((0, 1),), ((0, 1), (2, 3))):
            self.assertTrue(has_isolated_edge(edges))
            for policy in (UNIFORM, VARYING):
                self.assertEqual(list(witnesses(edges, policy)), [])

    def test_worked_triangle(self):
        edges = ((0, 1), (0, 2), (1, 2))
        example = {(0, 1): 1, (0, 2): 2, (1, 2): 3}
        totals = [sum(w for edge, w in example.items() if v in edge) for v in VERTICES]
        self.assertEqual(totals, [3, 4, 5, 0])
        self.assertTrue(verify(edges, UNIFORM, example))
        self.assertIn(example, list(witnesses(edges, UNIFORM)))
        self.assertFalse(verify(edges, UNIFORM, dict.fromkeys(edges, 1)))
        self.assertFalse(verify(edges, UNIFORM, {**example, (0, 1): 9}))
        self.assertFalse(verify(edges, UNIFORM, {(0, 1): 1}))

    def check_policy(self, policy, expected_total):
        eligible = excluded = attempted = valid = 0
        for mask in range(1 << len(EDGES)):
            edges = tuple(e for i, e in enumerate(EDGES) if mask & (1 << i))
            with self.subTest(graph=edges):
                attempted += 3 ** len(edges)
                count = 0
                for candidate in witnesses(edges, policy):
                    self.assertTrue(verify(edges, policy, candidate))
                    count += 1
                if has_isolated_edge(edges):
                    excluded += 1
                    self.assertEqual(count, 0)
                else:
                    eligible += 1
                    self.assertGreater(count, 0)
                valid += count
        # Six single-edge graphs plus three perfect matchings are excluded.
        self.assertEqual((eligible, excluded, attempted, valid), (55, 9, 4096, expected_total))

    def test_uniform_all_64(self):
        """Uniform lists. 55 graphs with solutions, 9 without, 1861 valid assignments."""
        self.check_policy(UNIFORM, 1861)

    def test_varying_all_64(self):
        """Varying lists. 55 graphs with solutions, 9 without, 3041 valid assignments."""
        self.check_policy(VARYING, 3041)


if __name__ == "__main__":
    unittest.main(verbosity=2)
