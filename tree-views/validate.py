# SPDX-License-Identifier: MIT
"""Independent reader for the synthetic CMS fixtures only. Never supply real keys."""
from pathlib import Path
import subprocess
import sys

from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.kdf.hkdf import HKDF
from cryptography.hazmat.primitives.keywrap import aes_key_unwrap


def require(ok):
    if not ok:
        raise ValueError("inconsistent local CMS fixture")


def fields(body):
    """Yield (tag, contents, complete encoding) in this single-octet tag profile."""
    while body:
        tag, length = body[:2]
        start = 2
        if length >= 128:
            digits = length - 128
            require(1 <= digits <= 8 and len(body) >= digits + 2 and body[2] != 0)
            start += digits
            length = int.from_bytes(body[2:start], 'big')
            require(length >= 128)
        end = start + length
        require(end <= len(body))
        yield tag, body[start:end], body[:end]
        body = body[end:]


def read(body, tags):
    items = list(fields(body))
    require(bytes(t for t, _, _ in items) == bytes.fromhex(tags))
    return [v for _, v, _ in items]


def openssl(data, *args):
    return subprocess.check_output(['openssl', *args], input=data)


def identify(ori):
    oid, info = read(ori, '06 30')
    require(oid.hex() == '2a864886f70d0109100d03')  # id-ori-kem
    v, rid, kem, ct, kdf, n, wrap, encrypted = read(info, '02 80 30 04 30 02 30 04')
    require(v == b'\0' and len(rid) == 20 and n == b'\x20' and len(encrypted) == 40)
    expected = {'0609608648016503040402': 1088, '0609608648016503040403': 1568}
    require(expected.get(kem.hex()) == len(ct))
    require(kdf.hex() == '060b2a864886f70d010910031c')
    require(wrap.hex() == '060960864801650304012d')
    return rid, kem, ct, encrypted


def recover(folder, rid, kem, ct, encrypted):
    key = folder / (rid.hex() + '.pem')
    spki = openssl(b'', 'pkey', '-in', key, '-pubout', '-outform', 'DER')
    seq, = read(spki, '30')
    alg, _ = read(seq, '30 03')
    require(alg == kem)
    secret = openssl(ct, 'pkeyutl', '-decap', '-inkey', key)
    require(len(secret) == 32)
    # RFC 9629 Section 5. Fixed AES-256-Wrap, 32-octet KEK, no ukm.
    context = bytes.fromhex('3010 300b060960864801650304012d 020120')
    kek = HKDF(algorithm=hashes.SHA256(), length=32, salt=b'', info=context).derive(secret)
    return aes_key_unwrap(kek, encrypted)


def parse(raw):
    # Generic CMS decoding checks the outer framing only, not KEM semantics.
    require(openssl(raw, 'cms', '-cmsout', '-inform', 'DER', '-outform', 'DER') == raw)
    outer, = read(raw, '30')
    oid, explicit = read(outer, '06 a0')
    require(oid.hex() == '2a864886f70d0109100117')
    auth, = read(explicit, '30')
    version, recipients, eci, tag = read(auth, '02 31 30 04')
    require(version == b'\0' and len(tag) == 16)
    data, alg, encrypted = read(eci, '06 30 80')
    require(data.hex() == '2a864886f70d010701')
    cipher, params = read(alg, '06 30')
    require(cipher.hex() == '60864801650304012e')
    iv, tag_size = read(params, '04 02')
    require(len(iv) == 12 and tag_size == b'\x10')
    entries = list(fields(recipients))
    require(entries and all(t == 0xa4 for t, _, _ in entries))
    require(recipients == b''.join(sorted(enc for _, _, enc in entries)))
    return entries, eci, tag, iv, encrypted


def validate(folder):
    expected = (folder / 'plain.bin').read_bytes()
    files = sorted(folder.glob('*.der'))
    require(files)
    same_content = None
    known = {}
    count = 0
    for path in files:
        entries, eci, tag, iv, encrypted = parse(path.read_bytes())
        if same_content is None:
            same_content = (eci, tag)
        require(same_content == (eci, tag))
        selected = set()
        for _, ori, enc in entries:
            rid, kem, ct, wrapped = identify(ori)
            require(rid not in selected and known.setdefault(rid, enc) == enc)
            selected.add(rid)
            cek = recover(folder, rid, kem, ct, wrapped)
            require(AESGCM(cek).decrypt(iv, encrypted + tag, None) == expected)
            count += 1
    require({rid.hex() for rid in known} == {p.stem for p in folder.glob('*.pem')})
    print(f"objects={len(files)} distinct_recipients={len(known)} decryptions={count}")


if __name__ == '__main__':
    validate(Path(sys.argv[1]))
