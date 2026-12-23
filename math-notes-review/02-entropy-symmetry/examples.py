"""Eight explicit states on the 6,6,8,8 layout. Python 3.10+, no dependencies.

python3 examples.py -v                         # tests only
python3 examples.py --csv examples.csv         # run tests and write results

All entropies use bits. The formulas are analytic. The evaluations use binary64
arithmetic, with no sampling and no experimental data. Each penalty column B
has the convention ZY >= -B. The Peng columns are conditional on his Eq. (44).

"Mixed" means I/2, with a separate tensor factor for each indicated qubit.
The Bell pair is (|00> + |11>)/sqrt(2). Every remaining qubit in a product
or Bell example is an independent |0>.
GHZ_m = (|0...0> + |1...1>)/sqrt(2). The classical examples are diagonal in
the computational basis. Each a,c,d position records the same uniform bit T,
each b position records an independent uniform bit U shared within b.
One indicated position may instead record T XOR N, or a flagged erasure of T,
with independent Bernoulli(p) noise. The erasure register has three symbols.
Moving the flip from a6 to a1 is a relabeling, with the distinguished index
always 1. The program uses additive product entropies and exact marginal laws.
"""
import argparse
import csv
from dataclasses import dataclass
from itertools import product, permutations
from math import fsum, log2
from pathlib import Path
import unittest

SIZES = dict(a=6, b=6, c=8, d=8)
FAMILIES = {v: tuple(f"{v}{i}" for i in range(1, m + 1))
            for v, m in SIZES.items()}
ALL = frozenset().union(*FAMILIES.values())
P = 1 / 1024
H_NOISE = -P * log2(P) - (1 - P) * log2(1 - P)
T_REGISTERS = ALL.difference(FAMILIES["b"])


@dataclass(frozen=True)
class State:
    name: str
    model: str
    changed: str = ""

    def entropy(self, registers):
        """Entropy of any subset, including the empty and full systems."""
        r = frozenset(registers)
        if not r <= ALL:
            raise ValueError("unknown register")
        if self.model == "ghz":
            # Each nonempty proper marginal of a pure GHZ block has one bit.
            return sum(0 < len(r.intersection(f)) < len(f)
                       for f in FAMILIES.values())
        if self.model == "product":
            return len(r) if self.changed == "all" else int(self.changed in r)
        if self.model == "bell":
            return int(len(r.intersection({"c1", "c2"})) == 1)
        if self.model not in {"shared", "flip", "erase"}:
            raise ValueError("unknown state")
        u = int(not r.isdisjoint(FAMILIES["b"]))
        t = int(bool((r & T_REGISTERS) - {self.changed}))
        if self.changed not in r:
            return u + t
        if t:
            # A clean copy of T is visible. The only new uncertainty is N.
            return u + 1 + H_NOISE
        # A flipped fair bit is fair. A sole erasure symbol reveals the
        # flag and contains T precisely on the non-erased outcomes.
        return u + (1 if self.model == "flip" else H_NOISE + 1 - P)


STATES = (
    State("four_pure_GHZ_blocks", "ghz"),
    State("mixed_a6_only", "product", "a6"),
    State("all_independent_mixed", "product", "all"),
    State("Bell_c1_c2", "bell"),
    State("shared_bits", "shared"),
    State("flip_a6", "flip", "a6"),
    State("flip_a1", "flip", "a1"),
    State("erase_c8", "erase", "c8"),
)


def zy(state, a, b, c, d):
    """Evaluate from mutual informations, independently of certificates.py."""
    S = state.entropy

    def I(x, y, *z):
        return fsum([S((x, *z)), S((y, *z)), -S((x, y, *z)), -S(z)])

    return fsum([I(a, b), 2 * I(c, d, a), I(c, d, b),
                 I(a, c, d), I(a, d, c), -I(c, d)])


def directed(state):
    """All 172 within-family signed conditional entropies, indexed by (i,j)."""
    return {(x, y): state.entropy((x, y)) - state.entropy((y,))
            for family in FAMILIES.values() for x, y in permutations(family, 2)}


def benchmark(state):
    h = directed(state)
    delta = {v: fsum(t for (x, y), t in h.items() if x[0] == v)
             for v in SIZES}
    means = {v: delta[v] / (m * (m - 1)) for v, m in SIZES.items()}
    total = fsum(delta.values())
    eps, largest_mean = max(h.values()), max(means.values())
    samples = [zy(state, *t) for t in product(*FAMILIES.values())]
    fixed = samples[0]  # product enumerates (a1,b1,c1,d1) first
    mean = fsum(samples) / len(samples)
    transfer = fsum(w * delta[v] / SIZES[v]
                    for v, w in zip("abcd", (5, 2, 5, 5)))
    peng = fsum([17/10 * delta["a"], 3/5 * delta["b"],
                 41/56 * (delta["c"] + delta["d"])])
    return {
        "state": state.name,
        "noise_p": P if state.model in {"erase", "flip"} else 0,
        "full_entropy": state.entropy(ALL),
        "ZY_fixed": fixed, "ZY_mean": mean, "mean_minus_fixed": mean - fixed,
        "min_h": min(h.values()), "epsilon": eps,
        "negative_h_count": sum(t < 0 for t in h.values()),
        "zero_h_count": sum(t == 0 for t in h.values()),
        "positive_h_count": sum(t > 0 for t in h.values()),
        **{f"Delta_{v}": delta[v] for v in SIZES},
        **{f"delta_{v}": means[v] for v in SIZES},
        "Delta": total, "swap_allowance": transfer,
        "B_note220": 100000 * total,
        "B_Lean_max": 35696 * eps,
        "B_Lean_averaged": 35696 * largest_mean + transfer,
        "B_Lean_uniform": (11907/10) * total,
        "B_TeX_max": 65136 * eps,
        "B_TeX_averaged": 65136 * largest_mean + transfer,
        "B_TeX_uniform": (65161/30) * total,
        "B_Peng_weighted_conditional": peng,
        "B_Peng_uniform_conditional": 17/10 * total,
    }


class LaboratoryChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {s.name: benchmark(s) for s in STATES}

    def test_ghz_and_classical_zero_penalties(self):
        for i, entropy in [(0, 0), (4, 2)]:
            row = self.rows[STATES[i].name]
            self.assertEqual(row["full_entropy"], entropy)
            self.assertEqual(row["zero_h_count"], 172)
            self.assertEqual(row["ZY_fixed"], 0)
            self.assertEqual(row["Delta"], 0)
        self.assertEqual(STATES[0].entropy(["a3"]), 1)

    def test_product_rows_and_sharp_example(self):
        one = self.rows["mixed_a6_only"]
        self.assertEqual(one["positive_h_count"], 5)
        self.assertEqual(one["Delta"], 5 * one["epsilon"])
        self.assertEqual(one["Delta_a"], 5)
        all_mixed = self.rows["all_independent_mixed"]
        self.assertEqual(all_mixed["Delta"], 172)
        self.assertEqual(all_mixed["full_entropy"], 28)
        self.assertEqual(all_mixed["ZY_mean"], 0)

    def test_bell_has_two_negative_directions(self):
        h = directed(STATES[3])
        self.assertEqual({k: t for k, t in h.items() if t < 0},
                         {("c1", "c2"): -1, ("c2", "c1"): -1})
        row = self.rows["Bell_c1_c2"]
        self.assertEqual(row["positive_h_count"], 12)
        self.assertEqual(row["Delta_c"], 10)
        self.assertEqual(row["Delta"], 10)
        self.assertEqual(row["ZY_fixed"], 0)

    def test_swapping_the_flipped_register(self):
        spare, first = self.rows["flip_a6"], self.rows["flip_a1"]
        self.assertEqual(spare["ZY_fixed"], 0)
        self.assertAlmostEqual(first["ZY_fixed"], 2 * H_NOISE)
        for row in (spare, first):
            self.assertAlmostEqual(row["ZY_mean"], H_NOISE / 3)
            self.assertAlmostEqual(row["Delta_a"], 10 * H_NOISE)
        self.assertEqual(spare["Delta"], first["Delta"])
        self.assertEqual(spare["ZY_mean"], first["ZY_mean"])

    def test_erasure_asymmetry(self):
        h = directed(STATES[7])
        self.assertAlmostEqual(h["c8", "c1"], H_NOISE)
        self.assertAlmostEqual(h["c1", "c8"], P)
        row = self.rows["erase_c8"]
        self.assertAlmostEqual(row["Delta_c"], 7 * (H_NOISE + P))
        self.assertAlmostEqual(row["ZY_mean"], P / 8)
        self.assertEqual(row["ZY_fixed"], 0)

    def test_observed_bounds(self):
        for row in self.rows.values():
            self.assertLessEqual(row["mean_minus_fixed"], row["swap_allowance"] + 1e-12)
            for key, value in row.items():
                if key.startswith("B_"):
                    self.assertGreaterEqual(value + row["ZY_fixed"], -1e-12)
            for prefix in ("B_Lean", "B_TeX"):
                self.assertLessEqual(row[prefix + "_averaged"],
                                     row[prefix + "_uniform"] + 1e-10)
            self.assertLessEqual(row["B_Peng_weighted_conditional"],
                                 row["B_Peng_uniform_conditional"] + 1e-12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="write the results after all tests pass")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(LaboratoryChecks)
    test = unittest.TextTestRunner(verbosity=2 if args.verbose else 1).run(suite)
    if not test.wasSuccessful():
        raise SystemExit(1)
    if args.csv:
        rows = list(LaboratoryChecks.rows.values())
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
