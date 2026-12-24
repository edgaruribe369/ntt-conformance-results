"""Optional local benchmark. No external credentials, services or stored payloads.

Generate a separate timing file with --run new.csv. --check is offline and
requires only Python 3.11+. Each block has eight lots of 256 synthetic records.
"""
import argparse
import csv
from pathlib import Path
import os
import platform
import sqlite3
import sys
import tempfile
from time import perf_counter_ns

ROOT = Path(__file__).resolve().parent
LOTS, ROWS, TRIALS = 8, 256, 40
FIELDS = "block lot move_ns verify_ns total_ns prefix_ns records verified system arch python sqlite cryptography".split()


def connect(path):
    con = sqlite3.connect(path)
    try:
        if con.execute("PRAGMA journal_mode=DELETE").fetchone()[0] != 'delete':
            raise RuntimeError('expected rollback journal')
        con.execute("PRAGMA synchronous=FULL")
        if con.execute("PRAGMA synchronous").fetchone()[0] != 2:
            raise RuntimeError('could not set synchronous=FULL')
        return con
    except BaseException:
        con.close()
        raise


def run_block(block):
    import cryptography
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    from cryptography.hazmat.primitives.keywrap import aes_key_unwrap, aes_key_wrap
    system = [platform.system(), platform.machine(), platform.python_version(),
              sqlite3.sqlite_version, cryptography.__version__]
    with tempfile.TemporaryDirectory() as td:
        name = Path(td) / "fixture.sqlite"
        src, dst = os.urandom(32), os.urandom(32)
        expected = []
        db = connect(name)
        try:
            db.executescript("""
                CREATE TABLE envelopes(i INTEGER PRIMARY KEY, version INTEGER, wrapped BLOB);
                CREATE TABLE objects(i INTEGER PRIMARY KEY, nonce BLOB, data BLOB);
            """)
            with db:
                for i in range(LOTS*ROWS):
                    k, n, msg = os.urandom(32), os.urandom(12), os.urandom(4096)
                    expected.append(msg)
                    enc = AESGCM(k).encrypt(n,msg,i.to_bytes(8,'big'))
                    db.execute('INSERT INTO objects VALUES (?,?,?)',(i,n,enc))
                    db.execute('INSERT INTO envelopes VALUES (?,1,?)',(i,aes_key_wrap(src,k)))
                del k
        finally:
            db.close()
        out = []
        start = perf_counter_ns()
        for j in range(LOTS):
            lo, hi = j*ROWS, (j+1)*ROWS
            before = perf_counter_ns()
            db = connect(name)
            try:
                with db:
                    db.execute('BEGIN IMMEDIATE')
                    old = db.execute('SELECT i,wrapped FROM envelopes WHERE version=1 AND i>=? AND i<?',
                                     (lo,hi)).fetchall()
                    if len(old) != ROWS:
                        raise RuntimeError('unexpected version')
                    replacements = [(aes_key_wrap(dst,aes_key_unwrap(src,wrapped)),i)
                                    for i,wrapped in old]
                    if db.executemany('UPDATE envelopes SET version=2, wrapped=? WHERE i=? AND version=1',
                                      replacements).rowcount != ROWS:
                        raise RuntimeError('incomplete commit')
            finally:
                db.close()
            middle = perf_counter_ns()
            db = connect(name)
            try:
                verified = 0
                for i,w,n,c in db.execute('SELECT i, wrapped, nonce, data FROM envelopes JOIN objects USING(i) '
                                          'WHERE version=2 AND i>=? AND i<?',(lo,hi)):
                    msg = AESGCM(aes_key_unwrap(dst,w)).decrypt(n,c,i.to_bytes(8,'big'))
                    if msg!=expected[i]:
                        raise RuntimeError('incorrect payload')
                    verified += 1
                if verified != ROWS:
                    raise RuntimeError('incomplete recovery')
            finally:
                db.close()
            end = perf_counter_ns()
            out.append([block,j+1,middle-before,end-middle,end-before,end-start,ROWS,verified,*system])
        return out


def read(file):
    with open(file,newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames != FIELDS:
            raise ValueError('unexpected columns')
        rows=list(reader)
    if len(rows)!=TRIALS*LOTS:
        raise ValueError('incomplete study')
    result={}
    for i,d in enumerate(rows):
        block,lot,move,verify,total,prefix,records,ok=(int(d[k]) for k in FIELDS[:8])
        if (block,lot)!=(i//LOTS+1,i%LOTS+1) or min(move,verify)<=0 or total!=move+verify:
            raise ValueError('order or clock mismatch')
        times=result.setdefault(block,[])
        if records!=ROWS or ok!=ROWS or prefix < total + (times[-1] if times else 0):
            raise ValueError('verification or stopwatch mismatch')
        times.append(prefix)
    versions={tuple(d[k] for k in FIELDS[8:]) for d in rows}
    if len(versions)!=1:
        raise ValueError('inconsistent platform')
    return list(result.values()), versions.pop()


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    group=arg.add_mutually_exclusive_group(required=True)
    group.add_argument('--run',metavar='NEW.csv')
    group.add_argument('--check',nargs='?',const=ROOT/'delivery.csv')
    opt=arg.parse_args()
    if opt.run:
        with open(opt.run,'x',newline='') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(FIELDS)
            for i in range(TRIALS+1):
                values=run_block(i)
                if i:
                    writer.writerows(values)
    times,version=read(opt.run or opt.check)
    print(' '.join(version))
    print(TRIALS,'blocks of',LOTS,'lots of',ROWS,'verified records')
    for i in range(LOTS):
        z=sorted(row[i] for row in times)
        print(i+1,*[round(q/1e6,4) for q in (z[0],(z[19]+z[20])/2,z[37],z[-1])])
