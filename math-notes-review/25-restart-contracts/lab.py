"""Synthetic SQLite process experiment. Test data only. Run lab.py NEW_DIRECTORY."""
from contextlib import closing
from pathlib import Path
import csv
import json
import os
import platform
import selectors
import sqlite3
import subprocess
import sys
import tempfile
import cryptography
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cases import FIELDS, campaign, recourse


def open_db(path):
    db = sqlite3.connect(path.as_uri()+'?mode=rw',uri=True,isolation_level=None,timeout=0)
    db.execute('PRAGMA synchronous=FULL')
    if db.execute('PRAGMA journal_mode').fetchone()[0] != 'wal':
        raise RuntimeError('WAL unavailable')
    return db


def worker(path,stage,lane,length,success):
    # A parent-held write transaction must keep every worker out for this check.
    db = open_db(path)
    try:
        db.execute('BEGIN IMMEDIATE')
    except sqlite3.OperationalError as exc:
        if exc.sqlite_errorcode != sqlite3.SQLITE_BUSY:
            raise
    else:
        raise RuntimeError('expected parent lock')
    print('waiting',flush=True)
    key = sys.stdin.buffer.read()
    if len(key) != 32:
        raise RuntimeError('aborted')
    db.execute('PRAGMA busy_timeout=30000')
    db.execute('BEGIN IMMEDIATE')
    a = db.execute('SELECT cursor FROM state').fetchone()[0]
    b = a+length
    if not 0 <= a < b <= 16384:
        raise RuntimeError('outside test quota')
    db.execute('UPDATE state SET cursor=?',(b,))
    db.execute('INSERT INTO ledger VALUES (?,?,?,?)',(stage,lane,a,b))
    db.execute('COMMIT')
    if not success:
        os._exit(73)  # Test exit after commit, no database close, no invocation.
    cipher = AESGCM(key)
    plaintext = os.urandom(48)
    context = bytes([stage,lane])
    for k in range(a,b):
        iv = b'R025'+k.to_bytes(8,'big')
        message = plaintext+k.to_bytes(8,'big')
        record = cipher.encrypt(iv,message,context)
        if cipher.decrypt(iv,record,context) != message:
            raise RuntimeError('unexpected plaintext')
    db.close()
    print('complete',a,b,flush=True)


def wave(path,key,stage,grants,truth,start):
    jobs = {}
    try:
        with closing(open_db(path)) as db, selectors.DefaultSelector() as pending:
            db.execute('BEGIN IMMEDIATE')
            for i,b in enumerate(grants):
                if b:
                    args = [sys.executable,'-B',str(Path(__file__).resolve()),'--worker',
                            str(path),str(stage),str(i),str(b),str(int(truth[i]))]
                    p = subprocess.Popen(args,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
                    jobs[i] = p
                    pending.register(p.stdout,selectors.EVENT_READ)
            while pending.get_map():
                ready = pending.select(timeout=45)
                if not ready:
                    raise TimeoutError('startup')
                for k,_ in ready:
                    if k.fileobj.readline() != b'waiting\n':
                        raise RuntimeError('failed readiness check')
                    pending.unregister(k.fileobj)
            db.execute('COMMIT')
            for p in jobs.values():
                p.stdin.write(key)
                p.stdin.close()
            for i,p in jobs.items():
                if p.wait(timeout=45) != (0 if truth[i] else 73):
                    raise RuntimeError('unexpected exit')
        # Reopen and check every committed position before any follow-up wave.
        done = exits = 0
        with closing(open_db(path)) as db:
            entries = db.execute('SELECT lane,a,b FROM ledger WHERE stage=? ORDER BY a',
                                 (stage,)).fetchall()
            if sorted(i for i,_,_ in entries) != sorted(jobs):
                raise RuntimeError('missing lane')
            for lane,a,b in entries:
                if a != start or b-a != grants[lane]:
                    raise RuntimeError('ledger discontinuity')
                start = b
                result = jobs[lane].stdout.read()
                if truth[lane]:
                    if result != f'complete {a} {b}\n'.encode():
                        raise RuntimeError('missing completion')
                    done += grants[lane]
                else:
                    if result:
                        raise RuntimeError('unexpected receipt')
                    exits += 1
            if db.execute('SELECT cursor FROM state').fetchone()[0] != start:
                raise RuntimeError('cursor mismatch')
        return start,done,len(jobs),exits
    finally:
        for p in jobs.values():
            if p.poll() is None:
                p.kill()
                p.wait()
            p.stdin.close()
            p.stdout.close()


def run(dest):
    dest.mkdir()
    rows = []
    for t,(tag,h,n,first,truth,j,report,label) in enumerate(campaign()):
        key = AESGCM.generate_key(bit_length=256)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp).resolve()/'local.sqlite'
            with closing(sqlite3.connect(path,isolation_level=None)) as db:
                db.execute('PRAGMA journal_mode=WAL')
                db.execute('CREATE TABLE state(cursor INTEGER NOT NULL)')
                db.execute('INSERT INTO state VALUES(0)')
                db.execute('CREATE TABLE ledger(stage INTEGER,lane INTEGER,a INTEGER,'
                           'b INTEGER, PRIMARY KEY(stage,lane), UNIQUE(a), UNIQUE(b))')
            p,x,w1,e1 = wave(path,key,0,first,truth,0)
            if not truth[j] or any(c!='?' and (c=='+')!=flag for c,flag in zip(report,truth)):
                raise RuntimeError('invalid report')
            second = recourse(first,n,report,label)
            q,y,w2,e2 = wave(path,key,1,second,[i==j for i in range(len(first))],p)
            if x+y < n:
                raise RuntimeError('target missed')
            row = [t,tag,h,n,report,label,j,p,sum(second),x,y,q,w1+w2,w1+w2,e1+e2,x+y,56*(x+y)]
            rows.append(row)
            print(*row,flush=True)
    with (dest/'observations.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(FIELDS)
        w.writerows(rows)
    versions = dict(python=platform.python_version(),sqlite=sqlite3.sqlite_version,
                    cryptography=cryptography.__version__,platform=platform.system(),
                    macos=platform.mac_ver()[0])
    (dest/'versions.json').write_text(json.dumps(versions,indent=2)+'\n')


if __name__ == '__main__':
    if len(sys.argv)==7 and sys.argv[1]=='--worker':
        worker(Path(sys.argv[2]),*map(int,sys.argv[3:]))
    elif len(sys.argv)==2:
        run(Path(sys.argv[1]))
    else:
        raise SystemExit('usage: python3 -B lab.py NEW_DIRECTORY')
