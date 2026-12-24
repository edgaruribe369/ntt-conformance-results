"""Disposable process-restart and authenticated round-trip experiment.

Use only with synthetic data. The orchestrator controls every worker and owns
the only fresh key per trial. No persistent keys or ciphertexts are created.
"""
import csv
import json
import os
from pathlib import Path
import platform
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory

import cryptography
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

from scenarios import FIELDS, plans, trials, size


def reopen(path):
    conn = sqlite3.connect(path.as_uri()+'?mode=rw', uri=True, isolation_level=None)
    if conn.execute("pragma journal_mode").fetchone()[0].lower() != 'wal':
        raise RuntimeError('unexpected journal mode')
    conn.execute("pragma synchronous=FULL")
    if conn.execute("pragma synchronous").fetchone()[0] != 2:
        raise RuntimeError('unexpected sync setting')
    return conn


def read(conn):
    (row,) = conn.execute('select high from counter').fetchall()
    return row[0]


def worker(path, expected, length, count):
    if not (0 <= count <= length and 0 <= expected < expected+length <= 4096):
        raise ValueError('invalid trial')
    key = sys.stdin.buffer.read()
    if len(key) != 32:
        raise ValueError('invalid fixture key')
    box = AESGCM(key)
    conn = reopen(path)
    conn.execute("begin immediate")
    start = read(conn)
    if start != expected:
        raise RuntimeError('unexpected reservation start, aborting')
    stop = start + length
    conn.execute("update counter set high=?", (stop,))
    conn.execute("commit")
    total = 0
    for i in range(start, start+count):
        msg = os.urandom(size(i))
        iv = b'P021' + i.to_bytes(8, 'big')
        context = b'local fixture' + len(msg).to_bytes(4,'big')
        ciphertext = box.encrypt(iv, msg, context)
        if box.decrypt(iv, ciphertext, context) != msg:
            raise RuntimeError('round trip failed')
        total += len(msg)
    print(json.dumps([start, stop, count, total]), flush=True)
    if count < length:
        os._exit(73)  # Intentional controlled process exit, no SQLite close.
    conn.close()


def campaign(folder):
    folder.mkdir(exist_ok=False)
    rows = []
    for plan, grants in plans().items():
        for trial, after in trials(grants):
            key = AESGCM.generate_key(bit_length=256)
            with TemporaryDirectory() as temp:
                path = Path(temp).resolve()/'trial.sqlite'
                db = sqlite3.connect(path, isolation_level=None)
                db.execute('pragma journal_mode=WAL')
                db.execute('pragma synchronous=FULL')
                db.execute('create table counter(high integer not null check(high between 0 and 4096))')
                db.execute('insert into counter values(0)')
                db.close()
                start = 0
                for j, (b, done) in enumerate(zip(grants, after)):
                    p = subprocess.run([sys.executable, '-B', str(Path(__file__).resolve()),
                                        '--worker', str(path), str(start), str(b), str(done)],
                                       input=key, stdout=subprocess.PIPE, timeout=30)
                    if p.returncode != (73 if done < b else 0):
                        raise RuntimeError('unexpected exit')
                    left, stop, matches, total = json.loads(p.stdout)
                    if (left, stop, matches) != (start, start+b, done):
                        raise RuntimeError('missing results')
                    db = reopen(path)
                    seen = read(db)
                    db.close()
                    if seen != stop:
                        raise RuntimeError('unexpected position, aborting')
                    rows.append((plan,trial,j,left,stop,done,matches,total,p.returncode,seen))
                    start = seen
    with (folder/'observations.csv').open('w', newline='') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow(FIELDS)
        w.writerows(rows)
    versions = {'macOS': platform.mac_ver()[0], 'architecture': platform.machine(),
                'python': platform.python_version(), 'sqlite': sqlite3.sqlite_version,
                'cryptography': cryptography.__version__}
    (folder/'versions.json').write_text(json.dumps(versions,indent=2)+'\n')


if __name__ == '__main__':
    if len(sys.argv)==6 and sys.argv[1]=='--worker':
        worker(Path(sys.argv[2]), *map(int,sys.argv[3:]))
    elif len(sys.argv)==2:
        campaign(Path(sys.argv[1]))
    else:
        raise SystemExit('usage: python3 -B lab.py NEW_OUTPUT_DIRECTORY')

