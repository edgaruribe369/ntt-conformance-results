# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Local demonstration only. All weights synthetic. All keys ephemeral.

The plaintext includes a private binding to the expected reference and policy.
The small reference audit recomputes the check. The larger worker trusts the publisher.
No key distribution, transport, persistent storage or replay service is provided.
"""
from hashlib import sha256
import json
import os
from hmac import compare_digest

from cryptography.hazmat.primitives.asymmetric import ed25519, mldsa
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.exceptions import InvalidSignature, InvalidTag

import router as r
from study import analyze, menu

DOMAIN = b"private-router/v1/menu/q1/4-8-16/"
ED, ML, NONCE, TAG = 64, 3309, 12, 16
HEADER = 32 + 8  # small example


def binding(case):
    # Synthetic reference data are local to both parties. Work in exact units.
    obj = [case["selected"], [[r._units(v) for v in row] for row in case["weights"]],
           [[r._units(v) for v in row] for row in case["box"]]]
    encoded = json.dumps(obj, separators=(",", ":")).encode("ascii")
    return sha256(DOMAIN + encoded).digest()


def content(case, bits, capacity):
    if (len(case["weights"]), len(case["box"])) not in ((8, 32), (256, 128)):
        raise ValueError("unexpected router dimensions")
    packed = r.pack(case, bits)
    if len(packed) > capacity or not r._passes(menu(case), bits):
        raise ValueError("uncertified or oversize release")
    return binding(case) + bytes(bits) + packed.ljust(capacity, b"\x00")


def seal(case, bits, capacity, context, secret, signers):
    """Use a fresh key per record. Context is agreed outside this package."""
    if len(context) != 32:
        raise ValueError("bad release context")
    nonce = os.urandom(NONCE)
    aad = DOMAIN + context
    body = nonce + AESGCM(secret).encrypt(nonce, content(case, bits, capacity), aad)
    return body + signers[0].sign(aad + body) + signers[1].sign(aad + body)


def open_approved(record, digest, shape, capacity, context, secret, public):
    """Trusted worker. Rely on publisher approval, without a reference matrix."""
    if shape not in ((8, 32), (256, 128)):
        raise ValueError("unsupported shape")
    n, d = shape
    header = 32 + n
    if len(context) != 32 or len(record) != NONCE+header+capacity+TAG+ED+ML:
        raise ValueError("unexpected record shape")
    aad = DOMAIN + context
    body = record[:-(ED+ML)]
    public[0].verify(record[-(ED+ML):-ML], aad+body)
    public[1].verify(record[-ML:], aad+body)
    raw = AESGCM(secret).decrypt(body[:NONCE], body[NONCE:], aad)
    if not compare_digest(raw[:32], digest):
        raise ValueError("wrong policy binding")
    bits = list(raw[32:header])
    r._validate(bits, n)
    end = header + sum(bits)*d//8
    if end > len(raw) or any(raw[end:]):
        raise ValueError("bad shape or padding")
    rows = []
    pos = header
    for b in bits:
        size = b*d//8
        v = int.from_bytes(raw[pos:pos+size], "big")
        pos += size
        codes = [(v >> (b*i)) & ((1 << b)-1) for i in reversed(range(d))]
        rows.append([(q - (1 << b) if q >= 1 << (b-1) else q) * (r.S >> (b-1))
                     for q in codes])
    return bits, rows, raw


def accept(record, expected, capacity, context, secret, public):
    """Stronger check for an auditor holding the full reference and policy."""
    shape = (len(expected["weights"]), len(expected["box"]))
    bits, _, raw = open_approved(record, binding(expected), shape, capacity, context, secret, public)
    if not compare_digest(raw, content(expected, bits, capacity)):
        raise ValueError("release does not match reference")
    return bits


def must_reject(exc, operation):
    try:
        operation()
    except exc:
        return
    raise AssertionError("a negative control was accepted")


def demo():
    cases = [r.example(i) for i in range(3)]
    plans = [analyze(c, menu(c)) for c in cases]
    cap = max(p["payload"] for p in plans)
    signers = (ed25519.Ed25519PrivateKey.generate(), mldsa.MLDSA65PrivateKey.generate())
    public = tuple(k.public_key() for k in signers)
    sizes = []
    for i, (c, p) in enumerate(zip(cases, plans)):
        # Trusted local release context. In deployment include expected base,
        # approved version and freshness state from an independent registry.
        ctx = sha256(b"local-fixture/" + bytes([i])).digest()
        key = AESGCM.generate_key(bit_length=256)
        record = seal(c, p["bits"], cap, ctx, key, signers)
        def check(data=record, expected=c, context=ctx, secret=key):
            return accept(data, expected, cap, context, secret, public)
        if check() != p["bits"]:
            raise AssertionError("unexpected precision assignment")
        sizes.append(len(record))
        for j in (NONCE, len(record)-ED-ML, len(record)-ML):
            changed = bytearray(record)
            changed[j] ^= 1
            must_reject(InvalidSignature, lambda: check(bytes(changed)))
        must_reject(ValueError, lambda: check(record[:-1]))
        must_reject(InvalidSignature, lambda: check(context=bytes(32)))
        must_reject(InvalidTag, lambda: check(secret=AESGCM.generate_key(bit_length=256)))
        must_reject(ValueError, lambda: check(expected=cases[(i+1) % 3]))
    if len(set(sizes)) != 1:
        raise AssertionError("unequal public lengths")
    return dict(capacity=cap, encrypted_header=HEADER, nonce_and_tag=NONCE+TAG,
                signature_bytes=ED+ML, record_lengths=sizes, accepted=3, negative_controls=21)


if __name__ == "__main__":
    print(json.dumps(demo(), indent=2))
