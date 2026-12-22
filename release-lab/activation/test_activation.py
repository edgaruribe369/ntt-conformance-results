# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Functional controls for all three variants using ephemeral local fixtures."""
import base64
from dataclasses import replace
import json
from threading import get_ident
import unittest
from unittest.mock import patch

import activation as a
from activation import d, load, session
from delivery.test_delivery import independent_fixture

MODES = ("context", "view", "overlap")


class ActivationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.signers, cls.trust = d.generate_signers()
        names = ("gate", "layer-1", "layer-2", "weights-α")
        cls.data = {name: bytes([i+1])*(117+i) for i, name in enumerate(names)}
        cls.policy = d.Policy("team", "local", "experiment", 7,
                              {k: d.Spec({"format": "bytes"}, 256) for k in names},
                              "gate", "agreement", "illustrative", 990000, 100)
        cls.score = d.Score(99, 100)
        cls.manifest, records, keys = d.publish(cls.policy, cls.data, cls.score, cls.signers)
        cls.selection = {n: (records[n], keys[n]) for n in reversed(names)}

    def args(self, **changes):
        return dict(policy=self.policy, manifest=self.manifest, trusted=self.trust,
                    selection=self.selection, minimum_generation=7) | changes

    def reject(self, **changes):
        args = self.args(**changes)
        with self.assertRaises(d.ReleaseError):
            session.together(**args)
        for mode in MODES:
            with self.subTest(mode=mode), self.assertRaises(d.ReleaseError):
                load(**args, mode=mode)

    def test_all_subsets_and_aad(self):
        body = json.loads(self.manifest)["body"]
        context = d._context(body["policy"], body["score"])
        for name in self.selection:
            self.assertEqual(a._prefix(context)+d._json(name), d._aad(context, name))
        for mask in range(1, 16):
            subset = {k: pair for i, (k, pair) in enumerate(self.selection.items())
                      if mask & (1 << i)}
            args = self.args(selection=subset)
            expected = list(session.together(**args).items())
            self.assertEqual(expected, [(k, self.data[k]) for k in subset])
            for mode in MODES:
                self.assertEqual(list(load(**args, mode=mode).items()), expected)

    def test_no_cross_call_authorization(self):
        self.assertEqual(load(**self.args()), self.data)
        for floor in (0, 8, True):
            self.reject(minimum_generation=floor)
        for change in ({"consumer": "different"}, {"evaluation_id": "other"},
                       {"generation": 9}, {"minimum_ppm": 990001}):
            self.reject(policy=replace(self.policy, **change))
        _, other = d.generate_signers()
        for i in range(2):
            keys = tuple((other if j == i else self.trust)[j] for j in range(2))
            self.reject(trusted=keys)
        self.assertEqual(load(**self.args()), self.data)

    def test_independent_fixture_and_quality(self):
        for score in (self.score, d.Score(98, 100), d.Score(99, 99), d.Score(101, 100)):
            m, records, keys = independent_fixture(self.policy, self.signers, score, self.data)
            selection = {k: (records[k], keys[k]) for k in self.data}
            if score != self.score:
                self.reject(manifest=m, selection=selection)
            else:
                for mode in MODES:
                    self.assertEqual(load(**self.args(manifest=m, selection=selection), mode=mode),
                                     self.data)

    def test_restricted_selection_and_complete_roster(self):
        restricted = replace(self.policy, selectable=("gate",))
        m, records, keys = d.publish(restricted, self.data, self.score, self.signers)
        selection = {k: (records[k], keys[k]) for k in records}
        self.reject(policy=restricted, manifest=m, selection=selection)
        selected = {"gate": selection["gate"]}
        self.assertEqual(load(**self.args(policy=restricted, manifest=m, selection=selected)),
                         {"gate": self.data["gate"]})
        # A valid signature alone does not make an inconsistent inventory valid.
        for defect in ("missing", "length", "format"):
            body = json.loads(m)["body"]
            if defect == "missing":
                del body["records"]["layer-1"]
            elif defect == "length":
                body["records"]["layer-1"]["bytes"] = 300
            else:
                body["records"]["layer-1"]["sealed_sha256"] = "invalid"
            signed = d.SIGN+d._json(body)
            ed, ml = [base64.b64encode(k.sign(signed)).decode("ascii") for k in self.signers]
            inconsistent = d._json(dict(body=body, ed25519=ed, ml_dsa_65=ml))
            self.reject(policy=restricted, manifest=inconsistent, selection=selected)

    def test_invalid_records_and_immutable_input(self):
        self.reject(selection={})
        for name, (record, key) in self.selection.items():
            for invalid in ((bytearray(record), key), (record, bytearray(key)), (record, key[:3]),
                            (record[:-1], key), (record, d.AESGCM.generate_key(256)),
                            (record[:-1]+bytes([record[-1]^1]), key)):
                self.reject(selection=self.selection | {name: invalid})

    def test_single_worker_threshold_and_failure(self):
        data = {"gate": b"a"*a.THRESHOLD, "other": b"b"*a.THRESHOLD}
        policy = replace(self.policy, components={
            k: d.Spec({"format": "bytes"}, len(v)) for k, v in data.items()})
        manifest, records, keys = d.publish(policy, data, self.score, self.signers)
        selected = {k: (records[k], keys[k]) for k in data}
        args = self.args(policy=policy, manifest=manifest, selection=selected)
        with patch.object(a, "ThreadPoolExecutor", wraps=a.ThreadPoolExecutor) as pool:
            load(**self.args())
            load(**(args | {"selection": {"gate": selected["gate"]}}))
            pool.assert_not_called()
            self.assertEqual(load(**args), data)
            pool.assert_called_once_with(max_workers=2)
        for pair in ((records["other"][:-1]+bytes([records["other"][-1]^1]), keys["other"]),
                     (records["other"], keys["gate"])):
            self.reject(policy=policy, manifest=manifest, selection=selected | {"other": pair})
        self.assertEqual(load(**args), data)

    def test_operation_counts_and_caller_thread(self):
        owner = get_ident()
        original_digest, cipher = a._digest, d.AESGCM
        for mode in MODES:
            digests, opens = [], []

            def observed_digest(record):
                digests.append((id(record), get_ident()))
                return original_digest(record)

            def observed_cipher(key):
                opens.append(get_ident())
                return cipher(key)

            # Force the concurrent branch on the small order-sensitive fixture.
            with (patch.object(a, "THRESHOLD", 1), patch.object(a, "_digest", observed_digest),
                  patch.object(a, "_prefix", wraps=a._prefix) as prefix,
                  patch.object(d, "_verify", wraps=d._verify) as verify,
                  patch.object(d, "AESGCM", observed_cipher)):
                for _ in range(2):
                    self.assertEqual(load(**self.args(), mode=mode), self.data)
                self.assertEqual((verify.call_count, prefix.call_count), (2, 2))
            self.assertCountEqual([item[0] for item in digests],
                                  [id(rec) for rec, _ in self.selection.values()]*2)
            self.assertTrue(all((tid != owner) == (mode == "overlap") for _, tid in digests))
            self.assertEqual(opens, [owner]*8)


if __name__ == "__main__":
    unittest.main()
