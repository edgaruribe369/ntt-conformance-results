# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Small edge fixtures assembled entirely inside temporary directories."""
import json
from pathlib import Path
from struct import pack
import tempfile
import unittest

from generate import generate
from reference import CHUNK, compute


class AgreementTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.roster = self.root/"roster.json"

    def write(self, examples, reference, candidate):
        self.roster.write_text(json.dumps(dict(evaluation_id="cases", tokenizer_id="ids",
                                               examples=examples)), encoding="utf-8")
        for name, ids in (("reference", reference), ("candidate", candidate)):
            (self.root/f"{name}.u32").write_bytes(pack(f"<{len(ids)}I", *ids))

    def test_threshold_by_example(self):
        self.write([["a", 99], ["b", 100]], [0]*199, [0]*98+[1, 1]+[0]*99)
        result = compute(self.root)
        self.assertEqual(result["decision"], "BELOW")
        self.assertEqual(result["examples_with_mismatches"], 2)
        self.assertEqual(result["examples_below_target"], 1)
        self.assertEqual(result["worst_floor_ppm"], 989898)
        self.assertEqual(result["global_floor_ppm"], 989949)

    def test_global_boundary_and_short_example(self):
        self.write([["a", 1], ["b", 99]], [0]*100, [0xFFFFFFFF]+[0]*99)
        result = compute(self.root)
        self.assertEqual(result["required"], 99)
        self.assertEqual(result["passed"], 99)
        self.assertEqual(result["decision"], "MEETS")
        self.assertEqual(result["examples_below_target"], 1)
        self.assertEqual(result["worst_floor_ppm"], 0)
        self.assertEqual(compute(self.root, 990001)["decision"], "BELOW")

    def test_unsigned_extremes_and_ties(self):
        self.write([["x", 3]], [0, 2**31, 2**32-1], [0, 0, 2**32-1])
        self.assertEqual(compute(self.root, 666666)["decision"], "MEETS")
        self.assertEqual(compute(self.root, 666667)["decision"], "BELOW")
        self.write([["x", 1]], [2**32-1], [2**32-1])
        self.assertEqual(compute(self.root, 1000000)["decision"], "MEETS")
        self.write([["x", 1]], [0], [2**32-1])
        self.assertEqual(compute(self.root, 0)["examples_below_target"], 0)

    def test_chunk_crossing(self):
        self.write([["x", CHUNK+1], ["y", 1]], [0]*(CHUNK+2),
                   [0]*(CHUNK-1)+[1, 2, 3])
        result = compute(self.root)
        self.assertEqual((result["mismatches"], result["examples_with_mismatches"]), (3, 2))
        self.assertEqual(result["examples_below_target"], 1)

    def test_lengths(self):
        for file in ("reference.u32", "candidate.u32"):
            for n in (0, 3, 5, 8):
                self.write([["x", 1]], [0], [0])
                (self.root/file).write_bytes(bytes(n))
                with self.assertRaises(ValueError):
                    compute(self.root)

    def test_roster(self):
        for invalid in ([], [["a", 0]], [["a", True]], [["b", 1], ["a", 1]],
                        [["a", 1], ["a", 1]], [["", 1]], [["x", 1, 2]]):
            self.write(invalid, [0, 0], [0, 0])
            with self.assertRaises(ValueError):
                compute(self.root)
        self.roster.write_text('{"examples":[],"examples":[]}', encoding="utf-8")
        with self.assertRaises(ValueError):
            compute(self.root)
        for target in (-1, 1000001, 0.5, True):
            with self.assertRaises(ValueError):
                compute(self.root, target)

    def test_generated_block(self):
        a, b = self.root/"a", self.root/"b"
        for directory in (a, b):
            generate(directory, 1)
        for path in a.iterdir():
            self.assertEqual(path.read_bytes(), (b/path.name).read_bytes())
        self.assertEqual(compute(a), dict(
            minimum_ppm=990000, trials=131072, examples=129, mismatches=1024,
            examples_with_mismatches=9, examples_below_target=8, worst_floor_ppm=0,
            global_floor_ppm=992187, passed=130048, required=129762, decision="MEETS"))
        with self.assertRaises(FileExistsError):
            generate(a, 1)


if __name__ == "__main__":
    unittest.main()
