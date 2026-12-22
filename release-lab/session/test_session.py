# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Functional equivalence and validation counts on local fixtures, outside timing."""
from dataclasses import replace
import json
from unittest import TestCase, main
from unittest.mock import patch

import session
from session import d, separate, together
from delivery.test_delivery import independent_fixture


class SessionTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.policy = d.Policy("local", "test", "router", 7, {
            f"slot-{i}": d.Spec({"encoding": "synthetic"}, 256) for i in range(4)
        }, "slot-0", "agreement", "sample-0", 990000, 100)
        cls.signers, cls.trust = d.generate_signers()
        cls.data = {k: bytes([17 + i]) * (127 + i) for i, k in enumerate(cls.policy.components)}
        cls.score = d.Score(99, 100)
        cls.manifest, cls.records, cls.keys = d.publish(
            cls.policy, cls.data, cls.score, cls.signers)
        cls.selection = {k: (cls.records[k], cls.keys[k]) for k in reversed(cls.data)}

    def call(self, reader, **changes):
        args = dict(policy=self.policy, manifest=self.manifest, selection=self.selection,
                    trusted=self.trust, minimum_generation=7)
        return reader(**{**args, **changes})

    def reject_both(self, **changes):
        for reader in (separate, together):
            with self.subTest(reader=reader.__name__), self.assertRaises(d.ReleaseError):
                self.call(reader, **changes)

    def test_all_nonempty_subsets_preserve_order_and_bytes(self):
        for mask in range(1, 1 << len(self.selection)):
            subset = {k: v for i, (k, v) in enumerate(self.selection.items()) if mask & (1 << i)}
            for reader in (separate, together):
                out = self.call(reader, selection=subset)
                self.assertEqual(list(out.items()), [(k, self.data[k]) for k in subset])

    def test_fresh_authorization_each_call(self):
        self.assertEqual(self.call(together), self.data)
        self.reject_both(minimum_generation=8)
        self.reject_both(minimum_generation=0)
        self.reject_both(policy=replace(self.policy, consumer="another-site"))
        self.reject_both(policy=replace(self.policy, evaluation_id="revised"))
        _, new_trust = d.generate_signers()
        for i in range(2):
            self.reject_both(trusted=tuple(new_trust[j] if i == j else self.trust[j]
                                           for j in range(2)))

    def test_record_validation_on_later_slots(self):
        for name, (record, key) in self.selection.items():
            self.reject_both(selection={**self.selection, name: (record, b"")})
            self.reject_both(selection={**self.selection, name: (record, d.AESGCM.generate_key(256))})
            self.reject_both(selection={**self.selection, name: (record[:-1], key)})
            alternate = bytes([record[0] ^ 1]) + record[1:]
            self.reject_both(selection={**self.selection, name: (alternate, key)})

    def test_independent_signed_quality_fixtures(self):
        for score, ok in ((d.Score(99, 100), True), (d.Score(98, 100), False),
                          (d.Score(99, 99), False), (d.Score(101, 100), False)):
            m, r, k = independent_fixture(self.policy, self.signers, score, self.data)
            args = dict(manifest=m, selection={name: (r[name], k[name]) for name in self.data})
            if ok:
                for reader in (separate, together):
                    self.assertEqual(self.call(reader, **args), self.data)
            else:
                self.reject_both(**args)

    def test_selection_scope(self):
        self.reject_both(selection={})
        p = replace(self.policy, selectable=("slot-1",))
        m, r, k = d.publish(p, self.data, self.score, self.signers)
        args = dict(policy=p, manifest=m)
        for reader in (separate, together):
            subset = {"slot-1": (r["slot-1"], k["slot-1"])}
            self.assertEqual(self.call(reader, **args, selection=subset),
                             {"slot-1": self.data["slot-1"]})
        self.reject_both(**args, selection={s: (r[s], k[s]) for s in r})

    def test_complete_descriptor_validation(self):
        # Publisher-signed fixtures with missing or inconsistent unrequested descriptors.
        import base64
        for defect in ("missing", "length", "digest"):
            body = json.loads(self.manifest)["body"]
            if defect == "missing":
                del body["records"]["slot-3"]
            elif defect == "length":
                body["records"]["slot-3"]["bytes"] = 300
            else:
                body["records"]["slot-3"]["sealed_sha256"] = "invalid"
            msg = d.SIGN + d._json(body)
            ed, ml = (base64.b64encode(s.sign(msg)).decode("ascii") for s in self.signers)
            manifest = d._json({"body": body, "ed25519": ed, "ml_dsa_65": ml})
            self.reject_both(manifest=manifest, selection={"slot-0": self.selection["slot-0"]})

    def test_operation_counts(self):
        # Count the exact sealed bytes hashed, excluding the separate AAD hashes.
        for reader, checks in ((separate, len(self.selection)), (together, 1)):
            module = d if reader is separate else session
            with (patch.object(d, "_verify", wraps=d._verify) as verify,
                  patch.object(module, "sha256", wraps=module.sha256) as digest,
                  patch.object(d, "AESGCM", wraps=d.AESGCM) as cipher):
                self.assertEqual(self.call(reader), self.data)
                self.assertEqual(verify.call_count, checks)
                self.assertEqual(cipher.call_count, len(self.selection))
                for record in self.records.values():
                    self.assertEqual(sum(c.args == (record,) for c in digest.call_args_list), 1)


if __name__ == "__main__":
    main()
