# SPDX-License-Identifier: MIT
"""Independent signer enumeration given local Sigstore root history JSON files."""
import itertools
import hashlib
import sys
import json
from pathlib import Path
from cryptography.hazmat.primitives import serialization, hashes
from cryptography.hazmat.primitives.asymmetric import ec


def canonical(v):
    # Only the data types present in the historical records are permitted.
    if isinstance(v, str):
        return '"' + v.replace('\\', '\\\\').replace('"', '\\"') + '"'
    if isinstance(v, list):
        return '[' + ','.join(map(canonical, v)) + ']'
    if isinstance(v, dict):
        return '{' + ','.join(canonical(k) + ':' + canonical(v[k]) for k in sorted(v)) + '}'
    assert isinstance(v, int)
    return json.dumps(v)


def key_record(key_id, value):
    assert hashlib.sha256(canonical(value).encode()).hexdigest() == key_id
    assert value['scheme'] == 'ecdsa-sha2-nistp256'
    raw = value['keyval']['public']
    if raw.startswith('04'):
        pub = ec.EllipticCurvePublicKey.from_encoded_point(ec.SECP256R1(), bytes.fromhex(raw))
    else:
        pub = serialization.load_pem_public_key(raw.encode())
    assert isinstance(pub.curve, ec.SECP256R1)
    return pub


def check(history):
    old = {}
    totals = [0] * 10
    used = set()
    length = slot_count = 0
    absence = {}
    for v in range(1, 17):
        raw = (history / f'{v}.root.json').read_bytes()
        digest = (Path(__file__).parent/'registry.sha256').read_text().splitlines()[v-1].split()[0]
        assert hashlib.sha256(raw).hexdigest()==digest
        record = json.loads(raw)
        s = record['signed']
        assert s['version'] == v and s['_type']=='root'
        body = canonical(s).encode()
        role = s['roles']['root']
        assert role['threshold'] == 3
        new = {i:key_record(i,s['keys'][i]) for i in role['keyids']}
        assert len(new) == len(role['keyids']) == 5
        assert len({p.public_numbers() for p in new.values()}) == 5
        assert all(old[i].public_numbers()==new[i].public_numbers() for i in old.keys() & new.keys())
        used.update(p.public_numbers() for p in new.values())
        public = old | new
        slots = record['signatures']
        assert len({x['keyid'] for x in slots}) == len(slots)
        sig = {x['keyid']:bytes.fromhex(x['sig']) for x in slots if x['sig']}
        for i, payload in sig.items():
            public[i].verify(payload,body,ec.ECDSA(hashes.SHA256()))
        if v == 1:
            assert len(sig) == 5
            old = new
            continue
        ids=len(old.keys() & new.keys())
        points=len({p.public_numbers() for p in old.values()} & {p.public_numbers() for p in new.values()})
        assert (ids,points)==((0,5) if v in (5,9,10) else (4,4) if v in (4,13) else (5,5))
        length += len(raw)
        slot_count += len(slots)
        if len(slots) != len(sig):
            absence[v] = len(slots)-len(sig)
        def costs(C):
            pairs = {(public[i].public_numbers(),sig[i]) for i in C}
            points = {p for p,_ in pairs}
            return (len(C),len(pairs),len(points),sum(len(sig[i]) for i in C),
                    sum(len(b) for _,b in pairs))
        old_cases = itertools.combinations(sig.keys() & old.keys(), 3)
        new_cases = itertools.combinations(sig.keys() & new.keys(), 3)
        cover = [costs(set(a+b)) for a,b in itertools.product(old_cases,new_cases)]
        best = tuple(map(min,zip(*cover)))
        assert (best in cover) == (v != 10)
        if v==10:
            assert len(cover)==100
            assert min(x[3] for x in cover if x[2]==3)==428
            assert min(x[2] for x in cover if x[3]==427)==4
        counts = costs(sig)
        print(v,len(raw),ids,points,counts,best)
        totals = [n+k for n,k in zip(totals, counts+best, strict=True)]
        old = new
    assert len(used)==7 and length==85500 and slot_count==85
    assert absence=={12:2,13:1,14:1}
    assert totals==[81,72,67,5757,5117,54,48,45,3824,3398]
    print('Totals', totals)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check(Path(sys.argv[1]))
