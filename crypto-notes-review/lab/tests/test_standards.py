"""Four published examples and four local EC round trips using fresh keys.

The EC tests exercise one OpenSSL installation. They are not independent
implementations. No production keys or network access are used. For the CLI
tests, set OPENSSL to an executable path if it is not the first one on PATH.
"""

import hashlib
import hmac
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


class KnownAnswerTests(unittest.TestCase):
    def test_sha256_abc(self):
        """NIST SHA-256 one-block example, pages 1–3.
        https://csrc.nist.gov/CSRC/media/Projects/Cryptographic-Standards-and-Guidelines/documents/examples/SHA256.pdf
        """
        self.assertEqual(
            hashlib.sha256(b"abc").hexdigest(),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        )

    def test_sha3_256_empty(self):
        """NIST SHA3-256 zero-bit example, page 37.
        https://csrc.nist.gov/CSRC/media/Projects/Cryptographic-Standards-and-Guidelines/documents/examples/SHA3-256_Msg0.pdf
        """
        self.assertEqual(
            hashlib.sha3_256(b"").hexdigest(),
            "a7ffc6f8bf1ed76651c14756a061d662f580ff4de43b49fa82d80a4b80f8434a",
        )

    def test_hmac_sha256_rfc4231_case_1(self):
        """RFC 4231 §4.2, https://www.rfc-editor.org/rfc/rfc4231#section-4.2"""
        self.assertEqual(
            hmac.digest(b"\x0b" * 20, b"Hi There", "sha256").hex(),
            "b0344c61d8db38535ca8afceaf0bf12b881dc200c9833da726e9376c2e32cff7",
        )


class OpenSSLStandardsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = shutil.which(os.environ.get("OPENSSL", "openssl"))
        if not path:
            raise unittest.SkipTest("OpenSSL CLI missing. Supply OPENSSL or set PATH.")
        cls.exe = str(Path(path).absolute())
        version = subprocess.check_output([cls.exe, "version"], text=True, timeout=20)
        if not re.match(r"OpenSSL (?:[3-9]|[1-9][0-9]+)\.", version):
            raise unittest.SkipTest(f"OpenSSL 3.0+ needed. Found {version.strip()}")

    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="standards-test-")
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)

    def cli(self, *args):
        result = subprocess.run(
            [self.exe, *args], cwd=self.folder, stdin=subprocess.DEVNULL,
            timeout=30, capture_output=True, check=False,
        )
        self.assertEqual(
            result.returncode, 0,
            f"openssl {' '.join(args)}: {result.stderr.decode(errors='replace')}",
        )
        return result.stdout

    def test_hkdf_sha256_rfc5869_case_1(self):
        """RFC 5869 A.1, https://www.rfc-editor.org/rfc/rfc5869#appendix-A.1"""
        # Public test constants only. Never pass production secrets in CLI arguments.
        base = ("kdf", "-binary", "-digest", "SHA256", "-kdfopt", "hexkey:" + "0b" * 22,
                "-kdfopt", "hexsalt:000102030405060708090a0b0c")
        extracted = self.cli(*base, "-kdfopt", "mode:EXTRACT_ONLY", "-keylen", "32", "HKDF")
        self.assertEqual(
            extracted.hex(),
            "077709362c2e32df0ddc3f0dc47bba6390b6c73bb50f9c3122ec844ad7c2b3e5",
        )
        output = self.cli(*base, "-kdfopt", "hexinfo:f0f1f2f3f4f5f6f7f8f9",
                          "-keylen", "42", "HKDF")
        self.assertEqual(
            output.hex(),
            "3cb25f25faacd57a90434f64d0362f2a2d2d0a90cf1a5a4c5db02d56ecc4c5bf"
            "34007208d5b887185865",
        )

    def keypair(self, curve, label):
        self.cli("genpkey", "-algorithm", "EC", "-pkeyopt", f"ec_paramgen_curve:{curve}",
                 "-out", f"{label}.pem")
        self.cli("pkey", "-in", f"{label}.pem", "-pubout", "-out", f"{label}.pub")

    def check_ecdh(self, curve, size):
        # Only compare the raw ECDH outputs. They are never used as session keys.
        self.keypair(curve, "alice")
        self.keypair(curve, "bob")
        a = self.cli("pkeyutl", "-derive", "-inkey", "alice.pem", "-peerkey", "bob.pub")
        b = self.cli("pkeyutl", "-derive", "-inkey", "bob.pem", "-peerkey", "alice.pub")
        self.assertEqual(len(a), size)
        self.assertEqual(len(b), size)
        self.assertTrue(hmac.compare_digest(a, b), "ECDH results differ")

    def check_ecdsa(self, curve, digest):
        self.keypair(curve, "signer")
        (self.folder / "manifest.txt").write_bytes(b"release=2026.12.1\n")
        self.cli("dgst", "-" + digest, "-sign", "signer.pem", "-out", "sig.der", "manifest.txt")
        self.cli("pkeyutl", "-verify", "-rawin", "-digest", digest,
                 "-pubin", "-inkey", "signer.pub", "-in", "manifest.txt", "-sigfile", "sig.der")

    def test_p384_ecdh_agreement(self):
        self.check_ecdh("P-384", 48)

    def test_p521_ecdh_agreement(self):
        self.check_ecdh("P-521", 66)

    def test_p384_ecdsa_sha384_dgst_to_pkeyutl(self):
        self.check_ecdsa("P-384", "sha384")

    def test_p521_ecdsa_sha512_dgst_to_pkeyutl(self):
        self.check_ecdsa("P-521", "sha512")


if __name__ == "__main__":
    unittest.main(verbosity=2)
