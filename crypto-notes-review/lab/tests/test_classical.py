"""Optional Node.js 22+ checks for today's algorithms, inspired by Note 14."""
from pathlib import Path
import shutil
import subprocess
import unittest


@unittest.skipUnless(shutil.which("node"), "Node.js absent")
class ClassicalTests(unittest.TestCase):
    def run_case(self, algorithm):
        subprocess.run(["node", str(Path(__file__).with_name("classical.mjs")), algorithm],
                       stdin=subprocess.DEVNULL, check=True, timeout=45)

    def test_aes_256_gcm(self):
        self.run_case("aes-256-gcm")

    def test_chacha20_poly1305(self):
        self.run_case("chacha20-poly1305")

    def test_rsa_pss_3072(self):
        self.run_case("rsa")

    def test_ed25519(self):
        self.run_case("ed25519")
