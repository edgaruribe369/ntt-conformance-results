# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Functional checks of packed scoring, profile queries and the receipt interface."""
from hashlib import sha256
import json
from pathlib import Path
from random import Random
from struct import pack
import subprocess
import sys
import tempfile
import unittest

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.asymmetric.mldsa import MLDSA65PrivateKey
from independent.generate import generate
from independent.reference import compute
import release_gate as gate

ROOT = Path(__file__).resolve().parent
M = 1_000_000


def pins(directory):
    result = dict(evaluation_id="edge-test", tokenizer_id="u32", generation=1)
    for key in ("reference_model", "candidate_model", "protocol"):
        result[key] = sha256(key.encode()).hexdigest()
    for key, file in (("roster", "roster.json"), ("reference", "reference.u32"),
                      ("candidate", "candidate.u32")):
        h = sha256()
        with (directory/file).open("rb") as stream:
            for block in iter(lambda: stream.read(65536), b""):
                h.update(block)
        result[key] = h.hexdigest()
    return result


def fixture(directory, lengths, counts):
    """Spread affected positions deterministically across each example."""
    data = {"evaluation_id": "edge-test", "tokenizer_id": "u32",
            "examples": [[f"row-{i:06d}", n] for i, n in enumerate(lengths)]}
    (directory/"roster.json").write_text(json.dumps(data), encoding="utf-8")
    rng = Random(92291)
    with (directory/"reference.u32").open("wb") as ref, (directory/"candidate.u32").open("wb") as cand:
        for n, k in zip(lengths, counts):
            seq = [rng.randrange(2**32) for _ in range(n)]
            seq[0] = 2**32-1
            ref.write(pack(f"<{n}I", *seq))
            for i in rng.sample(range(n), k):
                seq[i] ^= 0x80000000
            cand.write(pack(f"<{n}I", *seq))
    return pins(directory)


class GateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.signers = (Ed25519PrivateKey.generate(), MLDSA65PrivateKey.generate())
        cls.public = tuple(k.public_key() for k in cls.signers)

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.scope = fixture(self.root, [1, 99, 4900], [1, 0, 49])
        self.profile = gate.measure(self.root, self.scope)
        self.receipt = gate.sign(self.profile, self.scope, self.signers)

    def cli(self, status, *args):
        p = subprocess.run([sys.executable, "-B", str(ROOT/"release_gate.py"), *map(str, args)],
                           capture_output=True, text=True, timeout=30)
        self.assertEqual((p.returncode, p.stderr), (status, ""))
        return json.loads(p.stdout)

    def test_streaming_reference_and_chunks(self):
        sizes = [1, 1, 5, 32, 31, 99, 100, 101, 255, 256, 257, 4097]
        errors = [0, 1, 3, 16, 3, 1, 1, 1, 10, 6, 2, 5]
        scope = fixture(self.root, sizes, errors)
        reference = compute(self.root)
        for chunk in (1, 2, 3, 7, 31, 32, 100, 256, 257, 4096, sum(sizes), 2**24):
            actual = gate.measure(self.root, scope, chunk)
            self.assertEqual(actual, gate.histogram(sizes, errors))
            self.assertEqual(gate.assess(actual), reference)
        for bad in (True, 0, -1, 2**24+1, 3.5):
            with self.assertRaises(ValueError):
                gate.measure(self.root, scope, bad)

    def test_full_workload(self):
        directory = self.root/"large"
        generate(directory)
        scope = dict(pins(directory), evaluation_id="synthetic-cluster-v1",
                     tokenizer_id="synthetic-u32-v1")
        oracle = compute(directory)
        self.assertEqual(oracle, json.loads((ROOT/"independent"/"expected.json").read_text()))
        profile = gate.measure(directory, scope)
        self.assertEqual(gate.assess(profile), oracle)
        self.assertEqual(gate.assess(profile, policy="every-example")["decision"], "BELOW")

    def test_all_ppm_targets(self):
        # Exact cross multiplication is the independent specification. The last
        # ratio below sits less than a floating-point ulp below 999999 ppm.
        sizes = [1, 2, 3, 100, 7, 999_999_999_999]
        changes = [1, 0, 1, 1, 2, 1_000_000]
        profile = gate.histogram(sizes, changes)
        self.assertIn([999998, 1], profile["bins"])
        terms = [(n, M*(n-m)) for n, m in zip(sizes, changes)]
        total, passed = sum(sizes), sum(sizes)-sum(changes)
        for target in range(M+1):
            score = gate.assess(profile, target)
            below = sum(hits < n*target for n, hits in terms)
            if (score["examples_below_target"] != below
                    or score["required"] != -(-total*target//M)
                    or (score["decision"] == "MEETS") != (passed*M >= total*target)):
                self.fail(f"first inconsistent target {target}")

    def test_thresholds_and_minimum_trials(self):
        self.assertEqual(gate.assess(self.profile, 990000, 5000)["decision"], "MEETS")
        self.assertEqual(gate.assess(self.profile, 990001, 5000)["decision"], "BELOW")
        self.assertEqual(gate.assess(self.profile, 990000, 5001)["decision"], "INSUFFICIENT")
        for target in (0, 1, 990000, 990001, 1000000):
            observed = gate.assess(self.profile, target, 1, "every-example")
            self.assertEqual(observed["decision"], "BELOW" if target else "MEETS")
        for opts in ({"minimum_ppm": True}, {"minimum_ppm": -1}, {"minimum_ppm": M+1},
                     {"minimum_trials": 0}, {"minimum_trials": False}, {"policy": "missing"}):
            with self.assertRaises(ValueError):
                gate.assess(self.profile, **opts)

    def test_exact_classes(self):
        counts = [2, 0, 0, 1, 2, 0, 1]
        sizes = [200, 1, 99, 100, 200, 1, 100]
        scope = fixture(self.root, sizes, counts)
        profile = gate.measure(self.root, scope, 13)
        self.assertEqual(profile, dict(trials=701, mismatches=6, examples=7,
                         classes=[[1, 0, 2], [99, 0, 1], [100, 1, 2], [200, 2, 2]],
                         bins=[[990000, 4], [1000000, 3]]))
        self.assertEqual(gate.assess(profile, 990000, 1, "every-example")["decision"], "MEETS")
        self.assertEqual(gate.assess(profile, 990001, 1, "every-example")["decision"], "BELOW")

    def test_impossible_and_malformed_classes(self):
        # Three one-position examples cannot achieve any intermediate ppm bin.
        impossible = dict(trials=3, mismatches=2, examples=3,
                          bins=[[0, 1], [333333, 1], [M, 1]],
                          classes=[[1, 0, 1], [1, 1, 2]])
        with self.assertRaises(ValueError):
            gate.sign(impossible, self.scope, self.signers)
        # Test the largest permitted roster length and trial total algebraically
        # without allocating giant streams. The limits match layout().
        n, count = 2**40, 2**20 - 1
        upper = dict(trials=2**60-1, mismatches=0, examples=count+1,
                     classes=[[n-1, 0, 1], [n, 0, count]], bins=[[M, count+1]])
        self.assertEqual(gate.assess(upper, M)["decision"], "MEETS")
        for too_large in (dict(upper, trials=2**60, classes=[[n, 0, count+1]]),
                          dict(upper, trials=n+1, examples=1, bins=[[M, 1]],
                               classes=[[n+1, 0, 1]])):
            with self.assertRaises(ValueError):
                gate.assess(too_large)
        valid = gate.histogram([3, 3, 3], [0, 1, 1])
        for classes in ([], [[3, 0, 1], [3, 1, 1], [3, 1, 1]],
                        [[3, 1, 2], [3, 0, 1]], [[3, 0, 1], [3, 1, True]],
                        [[3, 0, 1], [3, 4, 2]], [[3, 0, 1], [3, 1, 1]],
                        [[3, 0, 1], [3, 1, 3]], [[3, 0, 1], [4, 1, 2]],
                        [[3, 0, 1], [3, 2, 2]], [[3, 0, 1], [3, 1]]):
            with self.assertRaises(ValueError):
                gate.assess(dict(valid, classes=classes))
        with self.assertRaises(ValueError):
            gate.assess({k: v for k, v in valid.items() if k != "classes"})

    def test_invalid_profiles(self):
        for bad in ({"examples": 0}, {"mismatches": -1}, {"trials": 0}, {"extra": 1},
                    {"bins": []}, {"bins": [[M+1, 3]]}, {"bins": [[1, 1], [1, 2]]},
                    {"bins": [[M, 2], [0, 1]]}, {"bins": [[True, 3]]},
                    {"bins": [[0, 0], [M, 3]]}, {"bins": [[M, 3]]}):
            with self.assertRaises(ValueError):
                gate.assess(dict(self.profile, **bad))

    def test_scope_and_generation(self):
        for key in gate.HASHES:
            altered = dict(self.scope, **{key: "f"*64})
            with self.assertRaises(ValueError):
                gate.verify(self.receipt, altered, self.public)
            if key in ("roster", "reference", "candidate"):
                with self.assertRaises(ValueError):
                    gate.measure(self.root, altered)
        for field in ("evaluation_id", "tokenizer_id"):
            alt = dict(self.scope, **{field: "different"})
            for fn in (lambda: gate.measure(self.root, alt),
                       lambda: gate.verify(self.receipt, alt, self.public)):
                with self.assertRaises(ValueError):
                    fn()
        for generation in (True, -1, 0, 2**63):
            with self.assertRaises(ValueError):
                gate.sign(self.profile, dict(self.scope, generation=generation), self.signers)
        end = dict(self.scope, generation=2**63-1)
        receipt = gate.sign(self.profile, end, self.signers)
        self.assertEqual(gate.verify(receipt, end, self.public), self.profile)
        with self.assertRaises(ValueError):
            gate.verify(self.receipt, end, self.public)

    def test_roster_and_length_contract(self):
        roster = self.root/"roster.json"
        valid = roster.read_bytes()
        for pairs in ([], [["a", 0]], [["a", True]], [["a", 1], ["a", 4999]],
                      [["b", 1], ["a", 4999]], [["a", 2**40+1]], [["", 5000]]):
            roster.write_bytes(gate.canonical(dict(json.loads(valid), examples=pairs)))
            with self.assertRaises(ValueError):
                gate.measure(self.root, pins(self.root))
        roster.write_bytes(b'{"examples":[],'+valid[1:])
        with self.assertRaises(ValueError):
            gate.measure(self.root, pins(self.root))
        roster.write_bytes(valid)
        for file in ("candidate.u32", "reference.u32"):
            path = self.root/file
            buf = path.read_bytes()
            for damaged in (buf[:-1], buf+b"x", b""):
                path.write_bytes(damaged)
                with self.assertRaises(ValueError):
                    gate.measure(self.root, pins(self.root))
            path.write_bytes(buf)

    def test_receipt_and_cli(self):
        self.assertEqual(gate.verify(self.receipt, self.scope, self.public), self.profile)
        for offset in (0, 64, len(self.receipt)-1):
            data = bytearray(self.receipt)
            data[offset] ^= 1
            with self.assertRaises(ValueError):
                gate.verify(bytes(data), self.scope, self.public)
        for keys in ((Ed25519PrivateKey.generate().public_key(), self.public[1]),
                     (self.public[0], MLDSA65PrivateKey.generate().public_key())):
            with self.assertRaises(ValueError):
                gate.verify(self.receipt, self.scope, keys)
        expected, receipt, ed, ml = (self.root/n for n in ("scope", "signed", "ed", "ml"))
        expected.write_bytes(gate.canonical(self.scope))
        receipt.write_bytes(self.receipt)
        ed.write_bytes(self.public[0].public_bytes_raw())
        ml.write_bytes(self.public[1].public_bytes_raw())
        args = ["--expected", expected, "--policy", "overall"]
        verify = ["verify", "--receipt", receipt, "--ed-public", ed, "--ml-public", ml]
        measured = self.cli(0, "measure", "--directory", self.root, *args)
        checked = self.cli(0, *verify, *args)
        self.assertEqual(checked, dict(measured, mode="verify"))
        self.assertEqual(checked["required"], 4950)
        self.assertEqual(self.cli(1, *verify, *args[:-1], "every-example")["decision"], "BELOW")
        self.assertEqual(self.cli(3, *verify, *args, "--minimum-trials", 5001)["decision"],
                         "INSUFFICIENT")
        self.assertEqual(self.cli(2, *verify, "--expected", expected), {"decision": "INVALID"})
        receipt.write_bytes(self.receipt[:-1])
        self.assertEqual(self.cli(2, *verify, *args), {"decision": "INVALID"})


if __name__ == "__main__":
    unittest.main()
