# SPDX-License-Identifier: MIT
"""Local OpenSSL CMS creation and authorized delivery controls. Synthetic keys only."""
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from validate import fields, read, require


def execute(path, *args, data=b'', success=True):
    p = run(['openssl', *args], input=data, cwd=path, capture_output=True)
    if success:
        p.check_returncode()
        return p.stdout
    return p


def tlv(tag, *items):
    b = b''.join(items)
    n = len(b)
    s = n.to_bytes((n.bit_length() + 7) // 8, 'big')
    return bytes([tag]) + (bytes([128 + len(s)]) + s if n >= 128 else bytes([n])) + b


def serial(t, b):
    if t == 0x30:  # RSA key transport
        _, rid, _, _ = read(b, '02 30 30 04')
    else:  # single recipient P-256 key agreement in this OpenSSL profile
        require(t == 0xa1)
        _, _, _, rek = read(b, '02 a0 30 30')
        pair, = read(rek, '30')
        rid, _ = read(pair, '30 04')
    _, number = read(rid, '30 02')
    return str(int.from_bytes(number, 'big'))


def test(path, kind):
    opts = []
    for i in ('1', '2', '3'):
        if kind == 'ec':
            alg = ['ec', '-pkeyopt', 'ec_paramgen_curve:P-256']
            param = ['-keyopt', 'ecdh_kdf_md:sha256']
        else:
            alg = ['rsa:2048']
            param = ['-keyopt', 'rsa_padding_mode:oaep', '-keyopt', 'rsa_oaep_md:sha256']
        execute(path, 'req', '-new', '-x509', '-newkey', *alg, '-noenc',
                '-subj', f'/CN=Test-{i}', '-keyout', i+'.key', '-out', i+'.pem', '-set_serial', i)
        opts.extend(['-recip', i+'.pem', *param])
    for length in (1, 127, 128, 256, 65535, 65536):
        plain = bytes(range(256)) * (length // 256) + bytes(range(length % 256))
        raw = execute(path, 'cms', '-encrypt', '-binary', '-aes-256-gcm', '-outform', 'DER', *opts, data=plain)
        info, = read(raw, '30')
        oid, exp = read(info, '06 a0')
        require(oid.hex() == '2a864886f70d0109100117')
        auth, = read(exp, '30')
        version, ris, eci, tag = read(auth, '02 31 30 04')
        _, alg, enc = read(eci, '06 30 80')
        cipher, _ = read(alg, '06 30')
        require(len(tag) == 16 and len(enc) == length and cipher.hex() == '60864801650304012e')
        entries = [(serial(t, b), full) for t, b, full in fields(ris)]
        require(sorted(s for s, _ in entries) == ['1','2','3'])
        checked = 0
        for n in (1,2,3):
            for group in combinations(entries, n):
                recipient_set = tlv(0x31, *(r for _, r in group))
                envelope = tlv(0x30, tlv(2, version), recipient_set, tlv(0x30, eci), tlv(4, tag))
                projected = tlv(0x30, tlv(6, oid), tlv(0xa0, envelope))
                require(n < 3 or projected == raw)
                for i, _ in group:
                    out = execute(path, 'cms', '-decrypt', '-binary', '-inform', 'DER',
                                  '-inkey', i+'.key', '-recip', i+'.pem', data=projected)
                    require(out == plain)
                    checked += 1
        print(f'{kind} payload={length} full={len(raw)} objects=7 decryptions={checked}')


def native(path):
    execute(path, 'req', '-new', '-x509', '-newkey', 'ed25519', '-noenc',
            '-subj', '/CN=Test-CA', '-keyout', 'ca.key', '-out', 'ca.pem')
    for i in ('512', '768', '1024'):
        execute(path, 'genpkey', '-algorithm', 'ML-KEM-'+i, '-out', i+'.key')
        execute(path, 'pkey', '-in', i+'.key', '-pubout', '-out', i+'.pub')
        execute(path, 'x509', '-new', '-subj', '/CN=Test-'+i, '-set_serial', i,
                '-force_pubkey', i+'.pub', '-CA', 'ca.pem', '-CAkey', 'ca.key', '-out', i+'.pem')
        execute(path, 'verify', '-CAfile', 'ca.pem', i+'.pem')
        p = execute(path, 'cms', '-encrypt', '-binary', '-aes-256-gcm', '-outform', 'DER',
                    i+'.pem', data=b'fixture', success=False)
        reason = 'unsupported keytype' if b'operation not supported for this keytype' in p.stderr else 'other'
        print(f'ML-KEM-{i} native CMS encrypt returncode={p.returncode}', reason if p.returncode else 'ok')


if __name__ == '__main__':
    with TemporaryDirectory(dir='.') as tmp:
        print(execute(tmp, 'version').decode().strip())
        native(tmp)
        test(tmp, 'ec')
        test(tmp, 'rsa')
