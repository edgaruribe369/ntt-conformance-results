# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Synthetic input, boundary, alignment and CLI checks."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from gate import compare, demo


def row(i, **changes):
    data = dict(example_id="private-example", position=i, top1_token_id=456789,
                evaluation_id="private-set", tokenizer_id="private-tokenizer")
    data.update(changes)
    return json.dumps(data).encode() + b"\n"


class Tests(unittest.TestCase):
    def cli(self, code, *args):
        p = subprocess.run([sys.executable, "-B", "gate.py", *args], text=True,
                           capture_output=True, cwd=Path(__file__).parent)
        self.assertEqual(p.returncode, code)
        self.assertEqual(p.stderr, "")
        self.assertNotIn("private", p.stdout)
        self.assertNotIn("456789", p.stdout)
        return json.loads(p.stdout)

    def test_demo(self):
        out = self.cli(0, "--demo")
        self.assertEqual((out["passed"], out["required"], out["trials"]), (4056, 4056, 4096))
        self.assertTrue(out["demo"])
        self.assertEqual(self.cli(1, "--demo", "--minimum-ppm", "995000")["decision"], "BELOW")

    def test_below_by_one(self):
        out = compare(demo(0), demo(41), "demo", "demo", 4096)
        self.assertEqual((out["decision"], out["passed"]), ("BELOW", 4055))

    def test_file_pair(self):
        with tempfile.TemporaryDirectory() as folder:
            a, b = [Path(folder) / ("private-" + suffix) for suffix in ("a", "b")]
            a.write_bytes(row(0) + row(1))
            b.write_bytes(row(0) + row(1, top1_token_id=1))
            flags = ["--evaluation-id", "private-set", "--tokenizer-id", "private-tokenizer",
                     "--expected-rows", "2", "--reference", a, "--candidate"]
            self.assertEqual(self.cli(3, *flags, b)["decision"], "INSUFFICIENT")
            self.assertEqual(self.cli(0, *flags, b, "--minimum-trials", "2",
                                      "--minimum-ppm", "500000")["passed"], 1)
            self.assertEqual(self.cli(2, *flags, a), {"decision": "INVALID"})
            b.write_bytes(row(1))
            self.assertEqual(self.cli(2, *flags, b), {"decision": "INVALID"})

    def test_trusted_roster(self):
        def expected(i):
            d = json.loads(row(i))
            del d["top1_token_id"]
            return json.dumps(d).encode()
        with tempfile.TemporaryDirectory() as folder:
            a, b, plan = [Path(folder)/name for name in ("a","b","roster")]
            flags = ["--evaluation-id","private-set","--tokenizer-id","private-tokenizer",
                     "--expected-rows","2","--minimum-trials","2","--reference",a,
                     "--candidate",b,"--roster",plan]
            for f in (a, b):
                f.write_bytes(row(0)+row(2))
            for rows in ([expected(0),expected(1)], [expected(0)], [expected(0),expected(2),expected(3)],
                         [row(0),row(2)]):
                plan.write_bytes(b"\n".join(rows))
                self.assertEqual(self.cli(2,*flags), {"decision":"INVALID"})
            plan.write_bytes(b"\n".join([expected(0),expected(2)]))
            self.assertTrue(self.cli(0,*flags)["roster_checked"])

    def test_alignment(self):
        ordered = [row(0), row(1)]
        for bad in ([row(0)], [], ordered[::-1], [row(0)]*2, [row(0), row(2)],
                    [row(0), row(1, example_id="different")]):
            with self.assertRaises(ValueError):
                compare(ordered, bad, "private-set", "private-tokenizer", 2)
        for bad in ([row(1)], ordered[::-1], [row(0)]*2):
            with self.assertRaises(ValueError):
                compare(bad, bad, "private-set", "private-tokenizer", 2)

    def test_schema_and_pins(self):
        for bad in (row(0, tokenizer_id="other"), row(0, evaluation_id="other"),
                    row(True), row(0, top1_token_id=-1), row(0, top1_token_id=1.5),
                    row(0, extra="field"), b"{}", b"\xff", b"\n", b" " * 65537,
                    b'{"position":0,' + row(0)[1:]):
            with self.assertRaises(ValueError):
                compare([row(0)], [bad], "private-set", "private-tokenizer", 1)

    def test_invalid_options(self):
        for args in ([], ["--private-option"], ["--demo", "--reference", "private-file"],
                     ["--demo", "--minimum-trials", "0"], ["--demo", "--minimum-ppm", "1000001"]):
            self.assertEqual(self.cli(2, *args), {"decision": "INVALID"})


if __name__ == "__main__":
    unittest.main()
