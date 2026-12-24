"""Optional fresh local measurements. Writes only a new aggregate timing CSV.
Run from this directory with a separate output name. No key or image is exported.
"""
import argparse
import csv
import os
import platform
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter_ns as clock
import cryptography
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

BLOCK = 256 * 1024
AAD = b"checkpoint test / ephemeral v1"


def parity(rows):
    total = 0
    for x in rows:
        total ^= int.from_bytes(x, "little")
    return total.to_bytes(BLOCK, "little")


def measurement(folder, image, kind, loss):
    # Fresh ephemeral key for one invocation only, generated outside the timer.
    aead = AESGCM(AESGCM.generate_key(bit_length=256))
    nonce = os.urandom(12)
    t0 = clock()
    body = aead.encrypt(nonce, image, AAD)
    t1 = clock()
    pieces = [body[i:i+BLOCK] for i in range(0, len(body), BLOCK)]
    rows = pieces * 2 if kind == 'copy' else pieces + [parity(pieces)]
    t2 = clock()
    files = [Path(folder) / str(i) for i in range(len(rows))]
    for f, row in zip(files, rows):
        with f.open('xb') as out:
            if out.write(row) != len(row):
                raise IOError('short write')
            out.flush()
            os.fsync(out.fileno())
    t3 = clock()
    keep = [i for i in range(3) if i != loss]
    if loss < 3:
        keep.append(3+loss if kind == 'copy' else 3)
    recovered = {i: files[i].read_bytes() for i in keep}
    t4 = clock()
    if loss < 3:
        recovered[loss] = recovered[loss+3] if kind == 'copy' else parity(recovered.values())
    data = b''.join(recovered[i] for i in range(3))
    t5 = clock()
    decoded = aead.decrypt(nonce, data, AAD)
    t6 = clock()
    if decoded != image:
        raise RuntimeError('round trip mismatch')
    return [kind, loss, len(image), len(rows), t1-t0,t2-t1,t3-t2,t4-t3,t5-t4,t6-t5,
            t3-t0,t6-t3,int(decoded == image)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_output")
    p.add_argument("--pairs",type=int,default=72)
    args = p.parse_args()
    if args.pairs < 1:
        p.error('need at least one pair')
    print(sys.version.split()[0], cryptography.__version__, platform.system(),
          platform.release(), platform.machine(), flush=True)
    with open(args.new_output,'x',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('pair order layout omitted plaintext_bytes rows seal_ns code_ns write_ns read_ns join_ns open_ns save_ns restore_ns verified'.split())
        for j in range(-6,args.pairs):
            msg = os.urandom(3*BLOCK - 16)
            order = ['copy','xor'] if j%2 == 0 else ['xor','copy']
            for pos,kind in enumerate(order):
                # Cycle through the original three unavailable systematic rows.
                with TemporaryDirectory(dir='.') as folder:
                    times = measurement(folder, msg, kind, j%3)
                if j >= 0:
                    w.writerow([j,pos]+times)

if __name__=="__main__":
    main()
