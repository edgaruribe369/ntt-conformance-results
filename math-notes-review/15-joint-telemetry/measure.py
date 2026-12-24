"""Optional encrypted restore experiment. No credentials or source data required.

Run with a fresh output name. Only a synthetic ciphertext is written to temporary
files. The catalog, generated keys, nonces, associated data and plaintext are in
memory. This is a local component timing study, not a storage service.
"""
from contextlib import closing
import argparse
import csv
import os
from pathlib import Path
import platform
import random
import sqlite3
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns as clock

import cryptography
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.keywrap import aes_key_unwrap, aes_key_wrap

SEED = 20261223
SIZES = (65536, 1048576)
PARTS = (1, 16)
COPIES = 24
PASSES = 24
WARM = 2

def populate(directory, db, wrapping_key):
    db.execute('PRAGMA temp_store=MEMORY')
    db.execute('CREATE TABLE meta(image INTEGER, part INTEGER, wrap BLOB, nonce BLOB, '
               'label BLOB, PRIMARY KEY(image, part))')
    inventory = []
    for size in SIZES:
        for count in PARTS:
            length = size // count
            for _ in range(COPIES):
                identity = len(inventory)
                path = Path(directory)/str(identity)
                image = os.urandom(size)
                with path.open('xb') as f:
                    for j in range(count):
                        label = f'trial/1/{identity}/{size}/{count}/{j}'.encode()
                        key = AESGCM.generate_key(bit_length=256)
                        nonce = os.urandom(12)
                        cipher = AESGCM(key).encrypt(nonce,image[j*length:(j+1)*length],label)
                        if len(cipher) != length+16 or f.write(cipher) != len(cipher):
                            raise RuntimeError('invalid object size')
                        db.execute('INSERT INTO meta VALUES (?, ?, ?, ?, ?)',
                                   (identity,j,aes_key_wrap(wrapping_key,key),nonce,label))
                inventory.append((identity,path,image,count,length+16))
    db.commit()
    return inventory

def restore(db, wrapping_key, item):
    identity,path,image,count,width = item
    t0 = clock()
    rows = db.execute('SELECT wrap, nonce, label FROM meta WHERE image=? ORDER BY part',
                      (identity,)).fetchall()
    t1 = clock()
    keys = [(AESGCM(aes_key_unwrap(wrapping_key,w)),n,a) for w,n,a in rows]
    t2 = clock()
    data = path.read_bytes()
    t3 = clock()
    plain = b''.join(aead.decrypt(nonce,data[i*width:(i+1)*width],label)
                     for i,(aead,nonce,label) in enumerate(keys))
    t4 = clock()
    if plain != image or len(rows)!=count or len(data)!=count*width:
        raise RuntimeError('invalid restore')
    return [identity,len(image),count,t1-t0,t2-t1,t3-t2,t4-t3,t4-t0,1]

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    print('Python',sys.version.split()[0],'cryptography',cryptography.__version__,
          'SQLite',sqlite3.sqlite_version,platform.system(),platform.release(),platform.machine())
    order = random.Random(SEED)  # Schedule only. All cryptographic inputs use OS randomness.
    with args.output.open('x', newline='', encoding='utf-8') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow('pass order image bytes parts lookup_ns unwrap_ns read_ns open_ns total_ns verified'.split())
        with TemporaryDirectory(dir='.') as directory, closing(sqlite3.connect(':memory:')) as db:
            wrapping = AESGCM.generate_key(bit_length=256)
            images = populate(directory,db,wrapping)
            for trial in range(-WARM,PASSES):
                positions = list(range(len(images)))
                order.shuffle(positions)
                for position,i in enumerate(positions):
                    result = restore(db,wrapping,images[i])
                    if trial>=0:
                        writer.writerow([trial,position]+result)

if __name__ == '__main__':
    main()
