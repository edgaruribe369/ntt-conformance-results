"""Independent, strict reader for this study's locally generated CMS fixtures.

Only a single explicit profile is accepted. This is not a general-purpose
CMS parser, certificate validator or verification of a sender signature.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

from cryptography.hazmat.primitives import hashes, keywrap
from cryptography.hazmat.primitives.asymmetric import mlkem
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.kdf.hkdf import HKDF


def _require(test, what):
    if not test:
        raise ValueError(what)


class _Reader:
    """Read the known one-octet tags and shortest definite length forms."""

    def __init__(self, data):
        self.data = data
        self.pos = 0

    def _take(self, count):
        start = self.pos
        self.pos += count
        _require(self.pos <= len(self.data), "truncated field")
        return self.data[start:self.pos]

    def get(self, tag):
        _require(self._take(1)[0] == tag, "unexpected DER tag")
        size = self._take(1)[0]
        if size >= 128:
            count = size - 128
            _require(1 <= count <= 126, "invalid length form")
            octets = self._take(count)
            size = int.from_bytes(octets, "big")
            _require(octets[0] and size >= 128, "nonminimal DER length")
        return self._take(size)

    def child(self, tag=0x30):
        return _Reader(self.get(tag))

    def expect(self, tag, value):
        _require(self.get(tag) == value, "unexpected field value")

    def finish(self):
        _require(self.pos == len(self.data), "extra DER fields")


# Fixed OID contents and DER constants are independent of the writer.
_AUTH_ENV = bytes.fromhex("2a864886f70d0109100117")
_DATA = bytes.fromhex("2a864886f70d010701")
_ORI_KEM = bytes.fromhex("2a864886f70d0109100d03")
_AES_GCM = bytes.fromhex("60864801650304012e")
_HKDF = bytes.fromhex("060b2a864886f70d010910031c")
_WRAP = bytes.fromhex("060960864801650304012d")
# RFC 9629 section 5, explicit DER of wrap AlgorithmIdentifier and kekLength.
_INFO = bytes.fromhex("3010300b060960864801650304012d020120")


def _recipient(item, keys, seen):
    item.expect(6, _ORI_KEM)
    kem = item.child()
    item.finish()
    kem.expect(2, b"\x00")
    ski = kem.get(0x80)
    _require(len(ski) == 20 and ski in keys and ski not in seen, "invalid recipient")
    seen.add(ski)
    key = keys[ski]
    if isinstance(key, mlkem.MLKEM768PrivateKey):
        kem.expect(0x30, bytes.fromhex("0609608648016503040402"))
        ct_len = 1088
    else:
        _require(isinstance(key, mlkem.MLKEM1024PrivateKey), "unsupported key type")
        kem.expect(0x30, bytes.fromhex("0609608648016503040403"))
        ct_len = 1568
    ct = kem.get(4)
    _require(len(ct) == ct_len, "unexpected KEM ciphertext length")
    kem.expect(0x30, _HKDF)
    kem.expect(2, b"\x20")
    kem.expect(0x30, _WRAP)
    wrapped = kem.get(4)
    _require(len(wrapped) == 40, "unexpected wrapped key length")
    kem.finish()
    kek = HKDF(hashes.SHA256(), 32, None, _INFO).derive(key.decapsulate(ct))
    return keywrap.aes_key_unwrap(kek, wrapped)


def check(wire, keys, plaintext):
    """Raise on any mismatch. Return the number of successful decryptions."""
    root = _Reader(wire)
    ci = root.child()
    root.finish()
    ci.expect(6, _AUTH_ENV)
    content = ci.child(0xa0)
    ci.finish()
    obj = content.child()
    content.finish()
    obj.expect(2, b"\x00")
    recipients = obj.child(0x31)
    encrypted = obj.child()
    encrypted.expect(6, _DATA)
    algorithm = encrypted.child()
    algorithm.expect(6, _AES_GCM)
    params = algorithm.child()
    algorithm.finish()
    nonce = params.get(4)
    _require(len(nonce) == 12, "unexpected nonce length")
    params.expect(2, b"\x10")
    params.finish()
    body = encrypted.get(0x80)
    _require(len(body) == len(plaintext), "unexpected body length")
    encrypted.finish()
    tag = obj.get(4)
    _require(len(tag) == 16, "unexpected GCM tag length")
    obj.finish()
    seen = set()
    previous = b""
    while recipients.pos < len(recipients.data):
        start = recipients.pos
        item = recipients.child(0xa4)
        encoded = recipients.data[start:recipients.pos]
        _require(previous <= encoded, "SET OF out of order")
        previous = encoded
        cek = _recipient(item, keys, seen)
        recovered = AESGCM(cek).decrypt(nonce, body + tag, None)
        _require(recovered == plaintext, "plaintext mismatch")
    _require(seen and seen == set(keys), "incomplete recipient set")
    return len(seen)
