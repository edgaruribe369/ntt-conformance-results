# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Generate invented ALB-style fixtures and exercise the offline importer."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


STAMP = "2026-01-01T00:00:00.000000Z"
ELB = "app/unit-test/0000000000000000"
CIPHER = "TLS_AES_128_GCM_SHA256"
HYBRID = "X25519MLKEM768"


def access(key="TID_demoA", kind="h2", cert="cert-demo", elb=ELB):
    return (f'{kind} {STAMP} {elb} 192.0.2.1:50001 192.0.2.2:80 0.000 0.001 0.000 '
            '200 200 42 77 "GET https://demo.invalid/private HTTP/2.0" '
            f'"Demo client \\"quoted\\"" {CIPHER} TLSv1.3 synthetic-arn '
            f'"TID_decoy" "demo.invalid" "{cert}" 1 {STAMP} '
            '"forward" "-" "-" "192.0.2.2:80" "200" "-" "-" ' + key)


def conn(key="TID_demoA", group=HYBRID, status="Success", elb=ELB):
    return (f'{STAMP} 192.0.2.1 50001 443 TLSv1.3 {CIPHER} 0.001 '
            f'"CN=synthetic certificate" - - {status} {key} {group} {elb} 192.0.2.3')


def write_demo(directory):
    folder = Path(directory)
    folder.mkdir()
    (folder / "access.log").write_text("\n".join([
        access(), access(), access("TID_demoB", "https", "session-reused"),
        access("TID_missing", "grpcs"), access(kind="wss")]) + "\n", encoding="utf-8")
    with gzip.open(folder / "connections.log.gz", "wt", encoding="utf-8") as out:
        out.write(conn("TID_demoB", "X25519") + "\n" + conn() + "\n")


class TestImport(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.out = self.root / "result"

    def run_cli(self, a, c, success=True):
        proc = subprocess.run([sys.executable, "-B", str(Path(__file__).with_name("alb_import.py")),
                               "--access", *a, "--connections", *c, "--out", self.out],
                              capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0 if success else 2, proc.stderr)
        visible = proc.stdout + proc.stderr
        if success:
            self.assertEqual(proc.stderr, "")
            self.assertEqual(set(p.name for p in self.out.iterdir()),
                             {"summary.json", "roster.csv", "observations.csv"})
            visible += "".join(path.read_text("utf-8") for path in self.out.iterdir())
        else:
            self.assertEqual(proc.stdout, "")
            self.assertNotIn("Traceback", proc.stderr)
        for marker in ("192.0.2.", "demo.invalid", "synthetic", "TID_", "cert-demo",
                       ELB, STAMP, str(self.root), "Secret", "Demo client"):
            self.assertNotIn(marker, visible)
        if success:
            summary = json.loads(proc.stdout)
            self.assertEqual(summary, json.loads((self.out / "summary.json").read_text("utf-8")))
            with (self.out / "roster.csv").open(encoding="utf-8", newline="") as f:
                roster = list(csv.reader(f))
            with (self.out / "observations.csv").open(encoding="utf-8", newline="") as f:
                obs = list(csv.reader(f))
            self.assertEqual(roster[0], ["request_id"])
            self.assertEqual(obs[0], ["request_id", "hop", "group", "source"])
            self.assertEqual(roster[1:], [[f"r{i:09d}"] for i in range(1, len(obs))])
            self.assertEqual(roster[1:], [row[:1] for row in obs[1:]])
            self.assertEqual({row[1] for row in obs[1:]}, {"edge"})
            self.assertEqual(len(obs)-1, summary["requests"])
            self.assertEqual(summary["requests"], summary["reported"] + summary["unknown"])
            self.assertEqual(summary["access_rows"],
                             summary["requests"] + sum(summary["excluded_by_type"].values()))
            self.assertEqual(summary["unknown"], sum(summary["unknown_by_reason"].values()))
            return summary, [tuple(row[2:]) for row in obs[1:]]

    def process(self, a, c, success=True):
        paths = [self.root / "access.log", self.root / "connections.log"]
        for path, rows in zip(paths, (a, c)):
            path.write_text("".join(row + "\n" for row in rows), encoding="utf-8")
        result = self.run_cli(paths[:1], paths[1:], success)
        if not success:
            self.assertFalse(self.out.exists())
        return result

    def test_demo_many_requests_one_connection(self):
        folder = self.root / "demo"
        write_demo(folder)
        s, obs = self.run_cli([folder / "access.log"], [folder / "connections.log.gz"])
        self.assertEqual(s["excluded_by_type"], {"wss": 1})
        self.assertEqual(s["session_reused_requests"], 1)
        self.assertEqual(obs, [(HYBRID, "reported")] * 2 +
                         [("X25519", "reported"), ("", "unknown")])

    def test_multiple_inputs_gzip_extensions_and_legacy(self):
        a, b, c, d = [self.root / f for f in ("a.log.gz", "b.log", "c.log", "d.log")]
        with gzip.open(a, "wt", encoding="utf-8") as out:
            out.write(access() + ' "-" "a b" "-" -\n')
        b.write_text(access("TID_demoB") + "\n" + access("TID_demoC"), encoding="utf-8")
        c.write_text(conn(group="4588").split(" " + ELB)[0], encoding="utf-8")
        d.write_text(conn("TID_demoB", "FutureKEM2048") + "\n" +
                     conn("TID_demoC").split(" " + HYBRID)[0], encoding="utf-8")
        s, obs = self.run_cli([a, b], [c, d])
        self.assertEqual(s["connections_without_elb"], 2)
        self.assertEqual(obs, [("4588", "reported"), ("FutureKEM2048", "reported"), ("", "unknown")])

    def test_unknown_retains_denominator_and_never_uses_header(self):
        ids = [f"TID_demo{i}" for i in range(6)]
        a = [access(i) for i in ids] + [access("-"), access().rsplit(" ", 1)[0]]
        c = [conn("TID_decoy"), conn("-"), conn(ids[0], "-"),
             conn(ids[1], status="Failed:Demo"), conn(ids[2]).replace("TLSv1.3", "TLSv1.2"),
             conn(ids[3]).replace(CIPHER, "-"), conn(ids[4], "=Secret123")]
        s, obs = self.process(a, c)
        self.assertEqual(obs, [("", "unknown")] * len(a))
        self.assertEqual(s["connections_without_id"], 1)
        self.assertEqual(s["unknown_by_reason"], {
            "unmatched_connection_id": 1, "no_access_connection_id": 2,
            "no_keyexchange": 1, "unusable_keyexchange": 1, "connection_not_successful": 1,
            "tls_metadata_mismatch": 1, "missing_tls_metadata": 1})

    def test_empty_connections_and_explicit_exclusions(self):
        s, obs = self.process([access(kind=k) for k in ("http", "https", "ws", "wss")], [])
        self.assertEqual(obs, [("", "unknown")])
        self.assertEqual(s["excluded_by_type"], {"http": 1, "ws": 1, "wss": 1})

    def test_group_filter(self):
        rejected = ["=Secret", "+Secret1", "-Secret1", "@Secret1", "TID_Secret123", "99999",
                    "Secret123.invalid", "192.0.2.1", "https://demo.invalid", "X" * 65 + "1"]
        _, obs = self.process([access(str(i)) for i in range(len(rejected))],
                              [conn(str(i), value) for i, value in enumerate(rejected)])
        self.assertEqual(obs, [("", "unknown")] * len(rejected))

    def test_reject_ambiguous_input(self):
        for a, c in [([access()], [conn(), conn()]), ([access()], [conn(), conn(group="X25519")]),
                     ([access()], [conn(elb="app/other/000")]),
                     ([access(), access(elb="app/other/000")], [conn()]),
                     ([access(kind="new")], [conn()]), ([access(kind="http")], [conn()]),
                     ([access(), ""], [conn()]), (["short"], [conn()]), ([access()], ["short"]),
                     ([access().replace('"GET', 'GET')], [conn()]),
                     ([access()], [conn().replace('"CN=', '"CN="')])]:
            with self.subTest(case=(len(a), len(c))):
                self.process(a, c, False)

    def test_corrupt_files_and_repeated_path(self):
        a, c = self.root / "a.log", self.root / "c.log.gz"
        a.write_text(access(), encoding="utf-8")
        for data in (b"Secret", gzip.compress(conn().encode())[:-4], gzip.compress(b"\xff")):
            c.write_bytes(data)
            self.run_cli([a], [c], False)
            self.assertFalse(self.out.exists())
        c.write_bytes(gzip.compress(conn().encode()))
        self.run_cli([a, a], [c], False)
        self.assertFalse(self.out.exists())

    def test_keep_previous_output(self):
        self.out.mkdir()
        marker = self.out / "roster.csv"
        marker.write_text("existing", encoding="utf-8")
        self.process_existing()

    def process_existing(self):
        folder = self.root / "demo"
        write_demo(folder)
        self.run_cli([folder / "access.log"], [folder / "connections.log.gz"], False)
        self.assertEqual((self.out / "roster.csv").read_text("utf-8"), "existing")
        self.assertEqual(len(list(self.out.iterdir())), 1)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--demo":
        write_demo(sys.argv[2])
    else:
        unittest.main()
