"""Offline OpenSSL smoke tests for key establishment and digital signatures.

Run with Python 3.11+ and OpenSSL 3.5+ on PATH, or set OPENSSL to the CLI
executable path. All key pairs are fresh and confined to temporary folders.
Sizes are byte counts. No private key or shared secret enters the test report.

Reference sizes: FIPS 203 table 3, FIPS 204 table 2, FIPS 205 and RFC 9909 table 1.
Public keys are measured in the DER SubjectPublicKeyInfo (SPKI) container.
The wrapped sizes here are regression expectations for the displayed profiles.
References: https://doi.org/10.6028/NIST.FIPS.203
            https://doi.org/10.6028/NIST.FIPS.204
            https://doi.org/10.6028/NIST.FIPS.205
            https://www.ietf.org/ietf-ftp/rfc/rfc9909.pdf#page=24

These are local functional checks against one library. They do not establish
cross-vendor interoperability, protocol security, or FIPS validation.
"""

import hmac
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


class PostQuantumTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = shutil.which(os.environ.get("OPENSSL", "openssl"))
        if not path:
            raise unittest.SkipTest("OpenSSL CLI missing. Supply OPENSSL or set PATH.")
        cls.exe = str(Path(path).absolute())
        version = subprocess.check_output([cls.exe, "version"], timeout=20, text=True)
        match = re.match(r"OpenSSL (\d+)\.(\d+)", version)
        if not match or tuple(map(int, match.groups())) < (3, 5):
            raise unittest.SkipTest(f"OpenSSL 3.5+ needed. Found {version.strip()}")
        cls.algorithms = {}
        for family in ("kem", "signature"):
            names = subprocess.check_output(
                [cls.exe, "list", f"-{family}-algorithms"], timeout=20, text=True
            )
            cls.algorithms[family] = set(re.findall(r"[a-zA-Z0-9-]+", names.upper()))

    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="pqc-test-")
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)

    def cli(self, *args, expected=0):
        result = subprocess.run(
            [self.exe, *args], cwd=self.folder, stdin=subprocess.DEVNULL,
            capture_output=True, timeout=60, check=False,
        )
        self.assertEqual(
            result.returncode, expected,
            f"openssl {' '.join(args)}: {result.stderr.decode(errors='replace')}",
        )
        return result

    def keypair(self, family, name, spki_bytes):
        if name.upper() not in self.algorithms[family]:
            self.skipTest(f"{name} absent from the active OpenSSL provider list")
        self.cli("genpkey", "-algorithm", name, "-out", "private.pem")
        self.cli("pkey", "-in", "private.pem", "-pubout", "-outform", "DER",
                 "-out", "public.der")
        original = (self.folder / "public.der").read_bytes()
        self.assertEqual(len(original), spki_bytes)
        self.cli("pkey", "-pubin", "-inform", "DER", "-in", "public.der",
                 "-pubout", "-outform", "PEM", "-out", "public.pem")
        encoded = self.cli("pkey", "-pubin", "-in", "public.pem", "-pubout",
                           "-outform", "DER").stdout
        self.assertEqual(original, encoded, "SPKI changed during DER–PEM–DER conversion")

    def check_kem(self, name, spki_bytes, ciphertext_bytes):
        self.keypair("kem", name, spki_bytes)
        self.cli("pkeyutl", "-encap", "-pubin", "-inkey", "public.pem",
                 "-out", "ciphertext.bin", "-secret", "sender.bin")
        self.assertEqual((self.folder / "ciphertext.bin").stat().st_size, ciphertext_bytes)
        self.cli("pkeyutl", "-decap", "-inkey", "private.pem",
                 "-in", "ciphertext.bin", "-out", "recipient.bin")
        sender = (self.folder / "sender.bin").read_bytes()
        recipient = (self.folder / "recipient.bin").read_bytes()
        self.assertEqual(len(sender), 32)
        self.assertEqual(len(recipient), 32)
        self.assertTrue(hmac.compare_digest(sender, recipient), "Shared secrets differ")

    def check_signature(self, name, spki_bytes, signature_bytes):
        self.keypair("signature", name, spki_bytes)
        message = self.folder / "manifest.txt"
        message.write_bytes(b"release=2026.12.1\n")
        self.cli("pkeyutl", "-sign", "-rawin", "-inkey", "private.pem",
                 "-in", message.name, "-out", "signature.bin")
        self.assertEqual((self.folder / "signature.bin").stat().st_size, signature_bytes)
        verify = ("pkeyutl", "-verify", "-rawin", "-pubin", "-inkey", "public.pem",
                  "-in", message.name, "-sigfile", "signature.bin")
        self.cli(*verify)
        message.write_bytes(b"release=2026.12.2\n")
        rejection = self.cli(*verify, expected=1)
        # A file or argument error must not count as a successful rejection.
        self.assertIn(b"Signature Verification Failure", rejection.stdout + rejection.stderr)

    def test_ml_kem_512_round_trip(self):
        self.check_kem("ML-KEM-512", 822, 768)

    def test_ml_kem_768_round_trip(self):
        self.check_kem("ML-KEM-768", 1206, 1088)

    def test_ml_kem_1024_round_trip(self):
        self.check_kem("ML-KEM-1024", 1590, 1568)

    def test_ml_dsa_44_signed_manifest(self):
        self.check_signature("ML-DSA-44", 1334, 2420)

    def test_ml_dsa_65_signed_manifest(self):
        self.check_signature("ML-DSA-65", 1974, 3309)

    def test_ml_dsa_87_signed_manifest(self):
        self.check_signature("ML-DSA-87", 2614, 4627)

    def test_slh_dsa_sha2_128s_signed_manifest(self):
        self.check_signature("SLH-DSA-SHA2-128s", 50, 7856)

    def test_slh_dsa_sha2_128f_signed_manifest(self):
        self.check_signature("SLH-DSA-SHA2-128f", 50, 17088)


if __name__ == "__main__":
    unittest.main(verbosity=2)
