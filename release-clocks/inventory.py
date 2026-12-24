# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Recompute certificates from a local cache named by Git blob IDs. No network."""
import base64
from hashlib import sha1, sha256
import json
from pathlib import Path
import re
import sys

BASE = Path(__file__).resolve().parent


def read(name):
    return json.loads((BASE / (name+'.json')).read_text())


def fingerprints(data):
    # Only these pinned Node headers use this particular string representation.
    if b'"-----BEGIN CERTIFICATE-----' in data:
        data = b''.join(re.findall(rb'"([^"\r\n]*)"', data)).replace(br'\n', b'\n')
    ders = [base64.b64decode(b''.join(x.split()), validate=True) for x in
            re.findall(rb'-----BEGIN CERTIFICATE-----(.*?)-----END CERTIFICATE-----',
                       data, flags=re.S)]
    if not ders or len(ders) != data.count(b'-----BEGIN CERTIFICATE-----') or \
            len(ders) != data.count(b'-----END CERTIFICATE-----'):
        raise ValueError("certificate framing")
    return {sha256(d).hexdigest() for d in ders}


def build(cache):
    sets = {}
    for row in read('node')['rows'] + read('python') + read('source'):
        blob = row['blob']
        if not re.fullmatch('[0-9a-f]{40}', blob):
            raise ValueError("invalid object ID")
        raw = (cache / blob).read_bytes()
        key = sha256(raw).hexdigest()
        if sha1(b'blob %d\0' % len(raw)+raw).hexdigest() != blob or key != row['bundle_sha256']:
            raise ValueError(blob)
        if key not in sets:
            sets[key] = fingerprints(raw)
        if len(sets[key]) != row['count']:
            raise ValueError(key)
    universe = sorted(set.union(*sets.values()))
    index = {h: i for i, h in enumerate(universe)}
    return dict(der=universe, masks={key: format(sum(1 << index[h] for h in values), 'x')
                                     for key, values in sorted(sets.items())})


if __name__ == '__main__':
    result = build(Path(sys.argv[1]))
    if result != read('sets'):
        raise SystemExit('Mismatch')
    print('Verified', len(result['masks']), 'raw files and', len(result['der']), 'identities')
