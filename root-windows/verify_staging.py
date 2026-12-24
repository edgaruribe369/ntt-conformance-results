#!/usr/bin/env python3
"""Verify the signed version links in pinned primary archival files."""
# SPDX-License-Identifier: MIT
import hashlib
import json
from pathlib import Path
from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import hashes, serialization
from cryptography.hazmat.primitives.asymmetric import ec, mldsa
from history import canonical

HERE = Path(__file__).resolve().parent


def open_archive(path, digest):
    raw = path.read_bytes()
    assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest() == digest
    return json.loads(raw), len(raw)


def parse_key(key):
    scheme = key['scheme']
    encoded = key['keyval']['public']
    if encoded.startswith('-----BEGIN PUBLIC KEY-----'):
        parsed = serialization.load_pem_public_key(encoded.encode())
    elif scheme == 'ecdsa-sha2-nistp256':
        parsed = ec.EllipticCurvePublicKey.from_encoded_point(ec.SECP256R1(), bytes.fromhex(encoded))
    else:
        raise AssertionError(f'Unsupported scheme {scheme}')
    if scheme == 'ecdsa-sha2-nistp256':
        assert isinstance(parsed, ec.EllipticCurvePublicKey) and parsed.curve.name == 'secp256r1'
    elif scheme == 'ecdsa-sha2-nistp384':
        assert isinstance(parsed, ec.EllipticCurvePublicKey) and parsed.curve.name == 'secp384r1'
    elif scheme == 'ml-dsa-44/1':
        assert isinstance(parsed, mldsa.MLDSA44PublicKey)
    else:
        raise AssertionError(f'Unsupported scheme {scheme}')
    return parsed, scheme


def check_signature(key, signature, body):
    pk, scheme = key
    if scheme == 'ml-dsa-44/1':
        pk.verify(signature, b'tuf\x01'+hashlib.sha512(body).digest())
    elif scheme == 'ecdsa-sha2-nistp384':
        pk.verify(signature, body, ec.ECDSA(hashes.SHA384()))
    else:
        pk.verify(signature, body, ec.ECDSA(hashes.SHA256()))


def valid_for(signatures, document, body):
    role = document['roles']['root']
    keys = {keyid:parse_key(document['keys'][keyid]) for keyid in role['keyids']}
    passed = set()
    for signature in signatures:
        keyid = signature['keyid']
        if keyid not in keys or not signature['sig']:
            continue
        try:
            check_signature(keys[keyid], bytes.fromhex(signature['sig']), body)
            passed.add(keyid)
        except InvalidSignature:
            continue
    assert len(passed) >= role['threshold'], (
        document['version'], len(passed), role['threshold']
    )
    return len(passed)


def audit(directory, expected, manifest):
    old = None
    for version in range(1, expected+1):
        relative = f'{directory}/{version}.root.json'
        current, size = open_archive(HERE/relative, manifest[relative])
        signed = current['signed']
        assert signed['_type']=='root' and signed['version']==version
        body = canonical(signed).encode()
        current_threshold = valid_for(current['signatures'], signed, body)
        previous_threshold = valid_for(current['signatures'], old, body) if old else None
        print(directory, version, size, signed['expires'], previous_threshold, current_threshold)
        old = signed


if __name__ == '__main__':
    manifest = {}
    for line in (HERE/'staging.git-blobs').read_text().splitlines():
        digest, relative = line.split()
        manifest[relative] = digest
    audit('classic-staging', 16, manifest)
    audit('pq-staging', 1, manifest)
