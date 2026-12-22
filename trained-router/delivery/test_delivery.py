# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline interoperability and acceptance-policy tests using synthetic records."""
import base64
from dataclasses import asdict, replace
import hashlib
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

from cryptography.hazmat.primitives.ciphers.aead import AESGCM

from .delivery import Policy, ReleaseError, Score, Spec, generate_signers, open_component, publish


def encode(value):
    return json.dumps(value, ensure_ascii=True, separators=(",", ":"), sort_keys=True).encode("ascii")


def independent_fixture(policy, signers, score, payloads):
    """Construct a dual-signed fixture without the publisher or its internal helpers."""
    scope = {"policy": asdict(policy), "score": asdict(score), "schema": "router-release-v1"}
    entries, records, keys = {}, {}, {}
    prefix = b"router-release-v1/record\0" + hashlib.sha256(encode(scope)).digest()
    for name, data in payloads.items():
        keys[name] = os.urandom(32)
        nonce = os.urandom(12)
        records[name] = nonce + AESGCM(keys[name]).encrypt(nonce, data, prefix + encode(name))
        entries[name] = {"bytes": len(data),
                         "sealed_sha256": hashlib.sha256(records[name]).hexdigest()}
    body = {**scope, "records": entries}
    msg = b"router-release-v1/signatures\0" + encode(body)
    envelope = {"body": body, "ed25519": base64.b64encode(signers[0].sign(msg)).decode(),
                "ml_dsa_65": base64.b64encode(signers[1].sign(msg)).decode()}
    return encode(envelope), records, keys


class DeliveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.policy = Policy("issuer", "site", "model", 7, {
            "router": Spec({"widths": [4, 6, 8, 6, 8, 4], "format": "q1"}, 128),
            "data": Spec({"format": "raw"}, 128)},
            "router", "accuracy", "heldout-v1", 990000, 100)
        cls.payloads = {"router": b"r" * 128, "data": b"d" * 128}
        cls.signers, cls.trusted = generate_signers()
        cls.score = Score(99, 100)
        cls.manifest, cls.records, cls.keys = publish(
            cls.policy, cls.payloads, cls.score, cls.signers)

    def open(self, **changes):
        options = dict(policy=self.policy, name="router", manifest=self.manifest,
                       record=self.records["router"], key=self.keys["router"],
                       trusted=self.trusted, minimum_generation=7)
        return open_component(**{**options, **changes})

    def test_open_each_component_in_isolation(self):
        self.assertNotEqual(self.keys["router"], self.keys["data"])
        for name in self.payloads:
            self.assertEqual(len(self.records[name]), 128+28)
            self.assertEqual(self.open(name=name, record=self.records[name], key=self.keys[name]),
                             self.payloads[name])

    def test_interoperability_and_independent_gate_check(self):
        for score, ok in [(Score(99, 100), True), (Score(98, 100), False),
                          (Score(99, 99), False), (Score(101, 100), False)]:
            with self.subTest(score=score):
                m, r, k = independent_fixture(self.policy, self.signers, score, self.payloads)
                args = dict(manifest=m, record=r["router"], key=k["router"])
                if ok:
                    self.assertEqual(self.open(**args), self.payloads["router"])
                else:
                    with self.assertRaises(ReleaseError):
                        self.open(**args)

    def test_export_matches_external_contract(self):
        envelope = json.loads(self.manifest)
        body = envelope["body"]
        self.assertEqual(body["score"], {"passed": 99, "trials": 100})
        self.assertEqual(body["policy"], asdict(self.policy))
        self.assertEqual(body["schema"], "router-release-v1")
        message = b"router-release-v1/signatures\0" + encode(body)
        for key, label in zip(self.trusted, ["ed25519", "ml_dsa_65"]):
            key.verify(base64.b64decode(envelope[label], validate=True), message)
        entries = body.pop("records")
        for name, sealed in self.records.items():
            self.assertEqual(entries[name], {"bytes": 128,
                             "sealed_sha256": hashlib.sha256(sealed).hexdigest()})
            prefix = b"router-release-v1/record\0" + hashlib.sha256(encode(body)).digest()
            restored = AESGCM(self.keys[name]).decrypt(sealed[:12], sealed[12:], prefix+encode(name))
            self.assertEqual(restored, self.payloads[name])

    def test_both_authorities_required(self):
        _, other = generate_signers()
        for pair in ((other[0], self.trusted[1]), (self.trusted[0], other[1]),
                     self.trusted[:1], (self.trusted[0], self.trusted[0])):
            with self.assertRaises(ReleaseError):
                self.open(trusted=pair)
        for field in ("ed25519", "ml_dsa_65"):
            envelope = json.loads(self.manifest)
            del envelope[field]
            with self.assertRaises(ReleaseError):
                self.open(manifest=encode(envelope))

    def test_scope_and_spec_must_match_exactly(self):
        changes = [dict(owner="other"), dict(consumer="other"), dict(model="different"),
                   dict(generation=8), dict(evaluation_id="new"), dict(metric="another"),
                   dict(gate_component="data"), dict(minimum_ppm=900000), dict(minimum_trials=99)]
        for spec in (Spec({"format": "q1", "widths": [4, 6, 8, 6, 8, 6]}, 128),
                     Spec(self.policy.components["router"].quantization, 129)):
            changes.append(dict(components={**self.policy.components, "router": spec}))
        for change in changes:
            with self.subTest(changed=next(iter(change))), self.assertRaises(ReleaseError):
                self.open(policy=replace(self.policy, **change))

    def test_slot_and_key_selection(self):
        for options in (dict(name="absent"), dict(name="data"),
                        dict(key=self.keys["data"]), dict(record=self.records["data"]),
                        dict(record=self.records["router"] + b"x"), dict(key=b"")):
            with self.assertRaises(ReleaseError):
                self.open(**options)
        pinned = replace(self.policy, selectable=("router",))
        manifest, records, keys = publish(pinned, self.payloads, self.score, self.signers)
        self.assertEqual(open_component(pinned, "router", manifest, records["router"], keys["router"],
                                       self.trusted, minimum_generation=7), self.payloads["router"])
        with self.assertRaises(ReleaseError):
            open_component(pinned, "data", manifest, records["data"], keys["data"],
                           self.trusted, minimum_generation=7)

    def test_freshness_floor_is_separate(self):
        self.assertEqual(self.open(minimum_generation=6), self.payloads["router"])
        for floor in (8, 0, True, None):
            with self.assertRaises(ReleaseError):
                self.open(minimum_generation=floor)

    def test_exact_ratios_and_publisher_checks(self):
        p = replace(self.policy, minimum_ppm=666667)
        with self.assertRaises(ReleaseError):
            publish(p, self.payloads, Score(200, 300), self.signers)
        for score in (Score(98, 100), Score(99, 99), Score(0, 0), Score(True, 100)):
            with self.assertRaises(ReleaseError):
                publish(self.policy, self.payloads, score, self.signers)
        for payloads in ({"router": b"x"}, {**self.payloads, "data": b"x" * 129}):
            with self.assertRaises(ReleaseError):
                publish(self.policy, payloads, self.score, self.signers)

    def test_manifest_framing_and_no_cross_release_mix(self):
        for data in (b"", b"{}", self.manifest + b"\n", b" " * (256*1024+1)):
            with self.assertRaises(ReleaseError):
                self.open(manifest=data)
        second, records, keys = publish(self.policy, self.payloads, self.score, self.signers)
        self.assertNotEqual(self.manifest, second)
        with self.assertRaises(ReleaseError):
            self.open(record=records["router"], key=keys["router"])

    def test_cli_emits_only_demo_summary(self):
        run = subprocess.run([sys.executable, "-B", "-m", "delivery.delivery"], check=True,
                             cwd=Path(__file__).resolve().parents[1], text=True, capture_output=True)
        summary = json.loads(run.stdout)
        self.assertEqual(set(summary), {"generation", "manifest_bytes", "quality_source",
                         "restored_bytes", "sealed_component_bytes", "selection", "status"})
        self.assertEqual(summary["status"], "verified")
        self.assertEqual(run.stderr, "")


if __name__ == "__main__":
    unittest.main()
