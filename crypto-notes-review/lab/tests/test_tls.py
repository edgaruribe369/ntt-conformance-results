"""Compare two local TLS 1.3 configurations using ssl.MemoryBIO and no sockets.

Run as a script to print observed Hello sizes. Each count includes the four-byte
handshake header and excludes TLS record headers. The default client may offer
more groups, key shares and padding than the X25519-only client. Differences
are for these two configurations, not a universal surcharge for one algorithm.
The server certificate uses RSA in both profiles. Only key agreement varies.

This narrow reader handles our own first, single-record Hello messages only.
No resumption, retry or fragmented Hello is expected. This experiment measures
neither network packets, latency, total handshake size nor certificate overhead.
Group IDs: https://www.iana.org/assignments/tls-parameters/
Wire format: TLS 1.3, RFC 8446 sections 4.1 and 4.2.8.
"""
from dataclasses import dataclass
import os
from pathlib import Path
import shutil
import ssl
import subprocess
import tempfile
import unittest


X25519 = 29
HYBRID = 4588  # X25519MLKEM768


@dataclass(frozen=True)
class Result:
    client_hello: int
    server_hello: int
    group: int
    server_share: int
    protocol: str
    cipher: str
    request: bytes
    response: bytes


def first_hello(flight, expected_type):
    """Extract one complete initial Hello from our in-memory TLS output."""
    if len(flight) < 9 or flight[0] != 22 or flight[5] != expected_type:
        raise ValueError("expected an initial handshake record")
    record_size = int.from_bytes(flight[3:5], "big")
    size = 4 + int.from_bytes(flight[6:9], "big")
    if size > record_size or len(flight) < 5 + record_size:
        raise ValueError("experiment requires an unfragmented Hello")
    return flight[5:5 + size]


def selected_share(hello):
    """Return the group ID and share length from the ServerHello key_share."""
    # Handshake header, legacy version, random, length-prefixed session ID,
    # negotiated cipher suite and one-byte legacy compression method.
    offset = 4 + 2 + 32
    offset += 1 + hello[offset] + 2 + 1
    end = offset + 2 + int.from_bytes(hello[offset:offset+2], "big")
    if end != len(hello):
        raise ValueError("unexpected ServerHello extension length")
    offset += 2
    while offset < end:
        kind = int.from_bytes(hello[offset:offset+2], "big")
        length = int.from_bytes(hello[offset+2:offset+4], "big")
        offset += 4
        if kind == 51:  # TLS key_share
            if length < 4:
                raise ValueError("experiment requires a direct ServerHello")
            group = int.from_bytes(hello[offset:offset+2], "big")
            size = int.from_bytes(hello[offset+2:offset+4], "big")
            if size + 4 != length or offset + length > end:
                raise ValueError("unexpected key share length")
            return group, size
        offset += length
    raise ValueError("no ServerHello key share")


def measure(cert, key, *, x25519_only=False):
    """Connect two new verified contexts and return nonsecret observations."""
    client = ssl.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
    client.load_verify_locations(cafile=str(cert))
    server = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    server.load_cert_chain(cert, key)
    for context in (client, server):
        context.minimum_version = context.maximum_version = ssl.TLSVersion.TLSv1_3
        if x25519_only:
            try:
                context.set_ecdh_curve("X25519")
            except (ValueError, NotImplementedError) as error:
                raise unittest.SkipTest("X25519 selection unavailable") from error

    ci, co, si, so = (ssl.MemoryBIO() for _ in range(4))
    c = client.wrap_bio(ci, co, server_hostname="localhost")
    s = server.wrap_bio(si, so, server_side=True)
    first = {}
    done = set()
    for _ in range(12):
        for label, peer, output, target in (("c", c, co, si), ("s", s, so, ci)):
            if label not in done:
                try:
                    peer.do_handshake()
                    done.add(label)
                except ssl.SSLWantReadError:
                    pass
            if output.pending:
                flight = output.read()
                first.setdefault(label, flight)
                target.write(flight)
        if len(done) == 2:
            break
    else:
        raise RuntimeError("handshake did not finish")

    ch = first_hello(first["c"], 1)
    sh = first_hello(first["s"], 2)
    group, share = selected_share(sh)
    if not c.getpeercert() or c.version() != s.version():
        raise RuntimeError("peer verification or negotiated protocol mismatch")

    c.write(b"ping")
    si.write(co.read())
    request = s.read(4)
    s.write(b"pong")
    ci.write(so.read())
    response = c.read(4)
    return Result(len(ch), len(sh), group, share, c.version(), c.cipher()[0],
                  request, response)


class LocalTLSTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        exe = shutil.which(os.environ.get("OPENSSL", "openssl"))
        if not exe or not ssl.HAS_TLSv1_3:
            raise unittest.SkipTest("requires an OpenSSL CLI and TLS 1.3 in Python")
        if not subprocess.check_output([exe, "version"], timeout=20).startswith(
                (b"OpenSSL 3.", b"OpenSSL 4.")):
            raise unittest.SkipTest("use OPENSSL to select OpenSSL 3.x or 4.x")
        folder = tempfile.TemporaryDirectory(prefix="local-tls-")
        cls.addClassCleanup(folder.cleanup)
        cls.cert = Path(folder.name) / "cert.pem"
        cls.key = Path(folder.name) / "key.pem"
        subprocess.run([
            exe, "req", "-x509", "-newkey", "rsa:2048", "-noenc", "-days", "1",
            "-subj", "/CN=localhost", "-addext", "subjectAltName=DNS:localhost",
            "-addext", "basicConstraints=critical,CA:FALSE",
            "-keyout", str(cls.key), "-out", str(cls.cert),
        ], check=True, capture_output=True, stdin=subprocess.DEVNULL, timeout=30)
        cls.default = measure(cls.cert, cls.key)
        if __name__ == "__main__":
            print(ssl.OPENSSL_VERSION, flush=True)
            print("Default:", cls.default, flush=True)

    def check_exchange(self, result):
        self.assertEqual(result.protocol, "TLSv1.3")
        self.assertEqual((result.request, result.response), (b"ping", b"pong"))
        self.assertGreater(result.client_hello, 0)
        self.assertGreater(result.server_hello, result.server_share)
        self.assertGreater(result.server_share, 0)

    def test_default_exchange(self):
        self.check_exchange(self.default)

    def test_x25519_exchange(self):
        result = measure(self.cert, self.key, x25519_only=True)
        type(self).control = result
        if __name__ == "__main__":
            print("X25519 only:", result, flush=True)
        self.check_exchange(result)
        self.assertEqual((result.group, result.server_share), (X25519, 32))

    def test_default_hybrid_share_if_selected(self):
        if self.default.group != HYBRID:
            self.skipTest(f"default selected group {self.default.group}, not X25519MLKEM768")
        self.assertEqual(self.default.server_share, 32 + 1088)


if __name__ == "__main__":
    unittest.main()
