"""Exact finite checks for a 28-register entropy comparison. Python 3.10+.

Run: python3 certificates.py -v

Source expressions: Claude, crypto-notes 000220, Theorem 1.1 and Section 7,
commit a9d52cd52f43. X. Peng, Hexagon 2612.02058v1, Theorem 15, eq. (44).
These checks cover formal expansions, finite orders and rational arithmetic.
They do not prove either source's quantum entropy inequality. In particular,
the 17/10 conclusion depends on Peng's proposed twelve-party inequality.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import unittest

SIZES = {"a": 6, "b": 6, "c": 8, "d": 8}


def subsets(items):
    seq = tuple(items)
    return [frozenset(t) for k in range(len(seq) + 1)
            for t in combinations(seq, k)]


class Form(dict):
    """Signed entropy coefficients. Drop zero terms and H(empty) = 0."""

    def __add__(self, other):
        out = Form(self)
        for key, value in other.items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return out

    def __rmul__(self, scalar):
        return Form({k: scalar * v for k, v in self.items() if scalar * v})

    def __sub__(self, other):
        return self + (-1) * other

    def evaluate(self, entropy):
        return sum(coeff * entropy(key) for key, coeff in self.items())


def H(*blocks):
    """Write H('a1 b2', 'c1') for entropy of the union of named registers."""
    key = frozenset(r for block in blocks for r in block.split())
    return Form({key: 1}) if key else Form()


def conditional(x, y):
    return H(x, y) - H(y)


def information(x, y, given=""):
    return H(x, given) + H(y, given) - H(x, y, given) - H(given)


def zhang_yeung():
    I = information
    return (I("a", "b") + 2 * I("c", "d", "a") + I("c", "d", "b")
            + I("a", "c", "d") + I("a", "d", "c") - I("c", "d"))


def peng_terms():
    """Right minus left of (44). Rows use c,d,a,a,a,a and c,d,b,b,b,b."""
    U, E = "c1 d1 c2 d2", "a1 a2 a3 a4"
    blocks = H("a3 a4 b3 b4") + H("c1 d1 a1 a2") + H("c2 d2 b1 b2")
    pairs, directed = Form(), Form()
    rows = [("c1", "d1", "a1", "a2", "a3", "a4", "a1", "a2"),
            ("c2", "d2", "b1", "b2", "b3", "b4", "a3", "a4")]
    for A, B, X, Xp, Y, Yp, Ei, Fi in rows:
        for left, right in [(X, Xp), (Y, Yp), (X, Y)]:
            pairs += conditional(left, right) + conditional(right, left)
        directed += (conditional(A, Ei) + conditional(X, A)
                     + conditional(B, Fi) + conditional(Y, B))
    return {"3I": 3 * information(U, E), "six pairs": pairs,
            "eight conditionals": directed, "three blocks": (-1) * blocks}


def collapse(form):
    """Identify labels. Count absolute coefficients for each extra occurrence."""
    result, costs = Form(), Counter()
    for key, coeff in form.items():
        counts = Counter(r[0] for r in key)
        result += coeff * H(*counts)
        for label, count in counts.items():
            costs[label] += abs(coeff) * (count - 1)
    return result, tuple(costs[v] for v in SIZES)


def downset_sums(v):
    """All ideals of the 3-label Boolean lattice, including empty and full."""
    alpha = {key - {v}: c for key, c in zhang_yeung().items() if v in key}
    contexts = subsets(set(SIZES) - {v})
    return [sum(alpha.get(key, 0) for key in ideal)
            for ideal in subsets(contexts)
            if all(key - {u} in ideal for key in ideal for u in key)]


def transfer_weights():
    """p = -minimum, q = maximum. Use max(2p,q) for the one-sided loss."""
    weights = []
    for v in SIZES:
        sums = downset_sums(v)
        weights.append(max(-2 * min(sums), max(sums)))
    return tuple(weights)


def coefficients(costs, weights):
    """One column per family, in units of its ordered penalty sum."""
    return tuple(Q(k, m * (m - 1)) + Q(w, m)
                 for k, w, m in zip(costs, weights, SIZES.values()))


def source_arithmetic():
    """Arithmetic for the averaged source comparisons, not a proof of averaging."""
    return {name: Q(c, 30) + Q(5, 6)
            for name, c in [("Lean", 92 * 388), ("TeX", 92 * 708)]}


def vamos(key):
    """Grouped Vamos table. It is a formal witness, not a quantum state."""
    if len(key) < 2:
        return 2 * len(key)
    return 3 if len(key) == 2 and key != {"a", "b"} else 4


class Certificates(unittest.TestCase):
    def test_zy_expansion_and_balance(self):
        zy = zhang_yeung()
        expected = {"a": -1, "c": -2, "d": -2, "ab": -1, "ac": 3,
                    "ad": 3, "bc": 1, "bd": 1, "cd": 3, "acd": -4, "bcd": -1}
        self.assertEqual(zy, {frozenset(k): c for k, c in expected.items()})
        for v in SIZES:
            self.assertEqual(sum(c for k, c in zy.items() if v in k), 0)

    def test_all_downsets(self):
        expected = {"a": (-2, 5), "b": (-1, 2), "c": (-2, 5), "d": (-2, 5)}
        for v in SIZES:
            scores = downset_sums(v)
            self.assertEqual(len(scores), 20)
            self.assertEqual((min(scores), max(scores)), expected[v])
        self.assertEqual(transfer_weights(), (5, 2, 5, 5))

    def test_weak_monotonicity_row_certificates(self):
        # A row has m-1 entries. After discarding 0, 1 or 2 entries, the
        # remaining sum equals the sum of all pair sums divided by n-1,
        # where n is the remaining count. Each pair sum is nonnegative by WM.
        for m in set(SIZES.values()):
            row = range(m - 1)
            for k in (0, 1, 2):
                for omit in combinations(row, k):
                    kept = set(row) - set(omit)
                    coeff = Counter()
                    for i, j in combinations(kept, 2):
                        coeff[i] += Q(1, len(kept) - 1)
                        coeff[j] += Q(1, len(kept) - 1)
                    self.assertEqual(coeff, {i: 1 for i in kept})
            # Fix x=0. In the sum over y != x, average z over all others.
            coeff = Counter()
            for y in range(1, m):
                for z in set(range(1, m)) - {y}:
                    coeff[y] += Q(1, m - 2)
                    coeff[z] += Q(1, m - 2)
            self.assertEqual(coeff, {i: 2 for i in range(1, m)})

    def test_peng_identity_and_costs(self):
        terms = peng_terms()
        self.assertEqual({name: collapse(f)[1] for name, f in terms.items()},
                         {"3I": (18, 0, 6, 6), "six pairs": (6, 6, 0, 0),
                          "eight conditionals": (0, 0, 0, 0),
                          "three blocks": (2, 2, 0, 0)})
        combined = sum(terms.values(), Form())
        self.assertEqual(len(set().union(*combined)), 12)
        self.assertEqual(collapse(combined), (zhang_yeung(), (26, 8, 6, 6)))

    def test_scalar_coefficients(self):
        _, costs = collapse(sum(peng_terms().values(), Form()))
        naive = tuple(sum(abs(c) for k, c in zhang_yeung().items() if v in k)
                      for v in SIZES)
        self.assertEqual(naive, (12, 4, 14, 14))
        self.assertEqual(max(coefficients(costs, naive)), Q(43, 15))
        corrected = coefficients(costs, transfer_weights())
        self.assertEqual(corrected, (Q(17, 10), Q(3, 5), Q(41, 56), Q(41, 56)))
        self.assertEqual(max(corrected), Q(17, 10))
        self.assertEqual(source_arithmetic(), {"Lean": Q(11907, 10),
                                               "TeX": Q(65161, 30)})

    def test_vamos_witness(self):
        # Disjoint physical subsets can overlap after mapping to labels.
        # Check every triple of label subsets, including all overlaps.
        labels = subsets(SIZES)
        self.assertEqual(vamos(set()), 0)
        for x, y, z in product(labels, repeat=3):
            ssa = vamos(x | z) + vamos(y | z) - vamos(x | y | z) - vamos(z)
            wm = vamos(x | y) - vamos(y) + vamos(x | z) - vamos(z)
            self.assertGreaterEqual(ssa, 0)
            self.assertGreaterEqual(wm, 0)
        self.assertEqual(zhang_yeung().evaluate(vamos), -1)
        repeated = lambda key: vamos({r[0] for r in key})
        self.assertEqual(sum(peng_terms().values(), Form()).evaluate(repeated), -1)
        terms = [conditional(f"{v}{i}", f"{v}{j}").evaluate(repeated)
                 for v, m in SIZES.items() for i in range(m) for j in range(m)
                 if i != j]
        self.assertEqual(terms, [0] * 172)


if __name__ == "__main__":
    _, costs = collapse(sum(peng_terms().values(), Form()))
    result = coefficients(costs, transfer_weights())
    print("Family order:", *SIZES)
    print("Collapse counts:", *costs)
    print("Transfer weights:", *transfer_weights())
    print("Conditional comparison:", *result, "maximum", max(result))
    for name, value in source_arithmetic().items():
        print(name, "averaged comparison arithmetic:", value)
    unittest.main()
