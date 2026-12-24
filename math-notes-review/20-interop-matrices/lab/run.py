"""Generate and test an ephemeral encrypted corpus. Use a new output directory."""
import argparse
import base64
import csv
import json
import os
import platform
from pathlib import Path
from struct import Struct
import subprocess
import tempfile

import cryptography
from cryptography.hazmat.backends.openssl.backend import backend
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

HERE = Path(__file__).resolve().parent
# AAD header = protocol label, writer, serial, generation, payload length.
HEADER = Struct('>4sBBHI')
SIZES = (0,1,2,7,8,15,16,17,31,32,33,63,64,65,255,256,257,511,512,513,
         1023,1024,1025,2047,2048,2049,4095,4096,4097,8191,8192,8193)
AAD_SIZES = (12,15,16,17,31,32,33,129)
WEIGHTS = ((1,2,3,5,9,44), (2,5,6,3,7,41), (3,7,2,6,8,38),
           (4,2,8,8,1,41), (5,4,3,4,8,40))
ENGINES = ('PyCA', 'Node crypto', 'Node WebCrypto', 'Java JCE', 'Swift CryptoKit')
FIELDS = 'writer reader case bytes aad_bytes generation floor authenticated exact eligible'.split()


def item(w, i):
    # Permute the prescribed version mix independently of key and payload generation.
    versions = [g for g, count in enumerate(WEIGHTS[w], 1) for _ in range(count)]
    gen = versions[(19*i + 7*w) % 64]
    size = SIZES[i % len(SIZES)]
    plen = AAD_SIZES[(i + i//32) % 8] - HEADER.size
    aad = HEADER.pack(b'GCM1', w, i, gen, size) + os.urandom(plen)
    return os.urandom(32), os.urandom(12), aad, os.urandom(size)


def version(*args):
    return subprocess.check_output(args, text=True, stderr=subprocess.STDOUT).splitlines()[0]


def prepare(tmp):
    subprocess.run(['javac', '-d', tmp, HERE/'Fixture.java'], check=True)
    java = ['java','-cp',tmp,'Fixture']
    subprocess.run(['swiftc','-module-cache-path',tmp/'cache',
                    HERE/'Fixture.swift','-o',tmp/'fixture'], check=True)
    versions = {
        'order': ENGINES,
        'python': platform.python_version(), 'cryptography': cryptography.__version__,
        'pyca_backend': backend.openssl_version_text(),
        'node': version('node','--version'),
        'node_openssl': version('node','-p','process.versions.openssl'),
        'java_provider': version(*java,'version'),
        'swift': version('swiftc','--version'),
        'cryptokit_platform': 'macOS ' + version('sw_vers','-productVersion')
    }
    calls = [None, ['node',HERE/'node.cjs','classic'], ['node',HERE/'node.cjs','web'],
             java, [tmp/'fixture']]
    return calls, versions


def invoke(call, op, rows):
    if call is None:
        method = 'encrypt' if op == 'seal' else 'decrypt'
        return [getattr(AESGCM(k),method)(iv,data,aad) for k,iv,aad,data in rows]
    # No session key, nonce, application data or sealed object is passed as an argument.
    feed = b''.join(b'\t'.join(map(base64.b64encode, row))+b'\n' for row in rows)
    result = subprocess.run([*call,op],input=feed,capture_output=True,timeout=120)
    if result.returncode or not result.stdout.endswith(b'\n'):
        raise RuntimeError('adapter did not finish '+op)
    out = result.stdout.split(b'\n')[:-1]
    if len(out) != len(rows):
        raise ValueError('wrong record count')
    return [base64.b64decode(line,validate=True) for line in out]


def experiment(calls):
    source = []
    envelopes = []
    for w, call in enumerate(calls):
        plain = [item(w,i) for i in range(64)]
        try:
            sealed = invoke(call,'seal',plain)
        except Exception:
            raise RuntimeError(f'writer {w} did not complete') from None
        for (key,iv,aad,data), blob in zip(plain,sealed,strict=True):
            if len(blob)!=len(data)+16:
                raise ValueError(f'writer {w} returned the wrong envelope length')
            envelopes.append((key,iv,aad,blob))
            source.append(data)
    results = []
    for r, call in enumerate(calls):
        try:
            opened = invoke(call,'open',envelopes)
        except Exception:
            raise RuntimeError(f'reader {r} did not complete') from None
        for j, data in enumerate(opened):
            w,i = divmod(j,64)
            aad = envelopes[j][2]
            label,writer,serial,generation,n = HEADER.unpack_from(aad)
            if (label,writer,serial,n)!=(b'GCM1',w,i,len(source[j])) or data!=source[j]:
                raise ValueError(f'byte mismatch at {(w,r,i)}')
            # Receiving an authenticated plaintext and accepting its generation are distinct.
            floor = r+2
            results.append((w,r,i,n,len(aad),generation,floor,1,1,int(generation>=floor)))
    return sorted(results)


def run(output):
    if output.exists():
        raise FileExistsError('choose a new output path')
    with tempfile.TemporaryDirectory() as tmp:
        calls,versions = prepare(Path(tmp))
        records = experiment(calls)
    if len(records)!=1600:
        raise RuntimeError('incomplete run')
    output.mkdir()
    with (output/'observations.csv').open('x',newline='') as f:
        table = csv.writer(f,lineterminator='\n')
        table.writerow(FIELDS)
        table.writerows(records)
    (output/'versions.json').write_text(json.dumps(versions,indent=2)+'\n')
    print('Verified reads:',len(records),'Below version floor:',sum(1-row[-1] for row in records))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    run(parser.parse_args().output)
