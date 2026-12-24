"""Temporary two-snapshot SQLite experiment. No external data."""
from contextlib import closing
from pathlib import Path
from time import perf_counter_ns as now
from tempfile import TemporaryDirectory
from random import Random
from struct import Struct
from fractions import Fraction as Q
import csv
import json
import os
import platform
import sqlite3
import sys
from design import SMALL,LARGE,draw,validate,adjudicate,plans
from frontier import COLS

ROOT=Path(__file__).resolve().parent
SEED=260123
RUNS=64
KEY=Struct('>HBB')
FIELDS='h method trial opens checks stale0 stale1 elapsed_ns'.split()


def situations():
    with (ROOT/'large.csv').open() as src:
        table=list(csv.DictReader(src))
    extra=[]
    for c in range(6):
        worst=max((r for r in table if int(r['changes'])<=c),key=lambda r:Q(r['coordinated']))
        extra.append(tuple(tuple(map(int,v)) for v in worst['history'].split()))
    return COLS+tuple(extra)


def assignment(x):
    n=4 if len(x)==4 else 8
    before=set()
    after=set()
    for i,(a,b,c) in enumerate(x):
        before.update(range(i*n,i*n+a))
        after.update(range(i*n,i*n+c))
        after.update(range(i*n+a,i*n+a+b-c))
    return before,after


def sample(h,method,t):
    key=100000*h+1000*(SMALL+LARGE).index(method)+t
    days=draw(method,Random(SEED*10**8+key))
    validate(method,days)
    return days


def cases():
    for h,x in enumerate(situations()):
        n=4 if len(x)==4 else 8
        for name in (SMALL if n==4 else LARGE):
            for t in range(RUNS):
                yield h,x,n,name,t


def make(path):
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    from cryptography.hazmat.primitives.keywrap import aes_key_wrap,aes_key_unwrap
    src=os.urandom(32)
    dest=os.urandom(32)
    with closing(sqlite3.connect(path)) as db,db:
        db.execute('create table objects (identity blob primary key, envelope blob, nonce blob, data blob)')
        for h,x in enumerate(situations()):
            for day,failed in enumerate(assignment(x)):
                for i in range(16 if len(x)==4 else 80):
                    k=os.urandom(32)
                    nonce=os.urandom(12)
                    label=KEY.pack(h,day,i)
                    payload=label+bytes([1 if i in failed else 2])+bytes([i])*4091
                    enc=AESGCM(k).encrypt(nonce,payload,label)
                    old=aes_key_wrap(src,k)
                    new=aes_key_wrap(dest,aes_key_unwrap(src,old))
                    db.execute('insert into objects values(?,?,?,?)',(label,new,nonce,enc))
    return dest


def test(path,dest,out):
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    from cryptography.hazmat.primitives.keywrap import aes_key_unwrap
    with closing(sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)) as db:
        for h,x,n,name,t in cases():
            days=sample(h,name,t)
            events=[]
            stale=[0,0]
            opens=0
            start=now()
            for day,items in enumerate(days):
                opens+=len({i//n for i in items})
                for i in items:
                    label=KEY.pack(h,day,i)
                    env,nonce,data=db.execute(
                        'select envelope,nonce,data from objects where identity=?',(label,)).fetchone()
                    key=aes_key_unwrap(dest,env)
                    body=AESGCM(key).decrypt(nonce,data,label)
                    if body[:4]!=label or body[4] not in (1,2) or body[5:]!=bytes([i])*4091:
                        raise ValueError('synthetic validation failure')
                    stale[day]+=int(body[4]==1)
                    events.append((day,i,'stale' if body[4]==1 else 'current'))
            status=adjudicate(days,events)
            interval=now()-start
            assert status==('detected' if sum(stale) else 'clean')
            out[n].writerow((h,name,t,opens,len(events),*stale,interval))


def run(folder):
    import cryptography
    for k in SMALL+LARGE:
        plans(k)
    folder.mkdir(exist_ok=False)
    env=[platform.system(),platform.release(),platform.machine(),sys.version.split()[0],
         sqlite3.sqlite_version,cryptography.__version__]
    (folder/'versions.json').write_text(json.dumps(env)+'\n')
    print(env,flush=True)
    with TemporaryDirectory(dir=folder) as tmp, (folder/'small.csv').open('x',newline='') as a, \
            (folder/'large.csv').open('x',newline='') as b:
        path=Path(tmp).resolve()/'snapshots.sqlite'
        key=make(path)
        out={4:csv.writer(a,lineterminator='\n'),8:csv.writer(b,lineterminator='\n')}
        for writer in out.values():
            writer.writerow(FIELDS)
        test(path,key,out)


if __name__=='__main__':
    if len(sys.argv)!=2 or not __debug__:
        raise SystemExit('python3 -B lab.py NEW_FOLDER')
    run(Path(sys.argv[1]))
