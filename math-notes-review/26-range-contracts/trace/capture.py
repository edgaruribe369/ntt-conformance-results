"""Run fixed local SELECTs through the SQLite VFS in reader.c."""
import argparse
import csv
import json
import platform
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run, Popen, PIPE
from hashlib import sha256
from fixture import ROOT, SOURCES, make, sqlite3, P, N

NAMES = ('fit','shift','holdout')


def expected():
    rows = []
    for path,_,_ in SOURCES:
        # SQL order is loss, proofs, approvals. Assemble by name below.
        with (ROOT.parents[1]/path).open(newline='') as f:
            it = csv.reader(f)
            next(it)
            rows.append(list(it))
    for group,cols in zip((rows[0],rows[2],rows[1]),((4,5),(3,4),(2,3))):
        for i in range(128):
            size = 1+((97*i+37)%481)
            start = (7919*i+51)%(len(group)+1-size)
            yield (start+1,size,size,*(sum(int(r[j]) for r in group[start:start+size]) for j in cols))


def build(tmp):
    db = tmp/'data.db'
    assert make(db) == N
    block = db.read_bytes()
    assert len(block) == N*P
    binary = tmp/'queries'
    run(['cc','-Wall','-Wextra','-O2','-std=c11',str(ROOT/'reader.c'),
         '-lsqlite3','-o',str(binary)],check=True)
    return binary,block


def execute(binary,read):
    observations,answers = [],[]
    with Popen([str(binary)],stdin=PIPE,stdout=PIPE) as child:
        try:
            kind,version = child.stdout.readline().decode().split()
            assert kind == 'V'
            for record in child.stdout:
                cmd,*numbers = record.decode().split()
                q,*args = map(int,numbers)
                assert q == len(answers)
                if cmd == 'R':
                    off,size = args
                    assert 0 <= off < off+size <= N*P
                    data = read(q,off,size)
                    assert len(data) == size
                    child.stdin.write(data)
                    child.stdin.flush()
                    observations.append((q,off,size))
                else:
                    assert cmd == 'A'
                    answers.append(tuple(args))
            assert child.wait(timeout=10) == 0
        finally:
            if child.poll() is None:
                child.kill()
    assert answers == list(expected())
    return version, observations, answers


def put(path,header,rows):
    with path.open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(rows)


def capture(out):
    out.mkdir()
    with TemporaryDirectory() as name:
        binary,block = build(Path(name))
        version,raw,answers = execute(binary,lambda q,i,n:block[i:i+n])
    put(out/'reads.csv','query,offset,bytes',raw)
    put(out/'answers.csv','query,first,length,count,sum1,sum2',
        ((q,*a) for q,a in enumerate(answers)))
    for j,label in enumerate(NAMES):
        records = [(q%128,i//P,(i+n+P-1)//P) for q,i,n in raw if q//128==j]
        put(out/(label+'.csv'),'query,start,end',records)
        print(label,len(records),'reads',len(set(a for _,a,b in records)),'pages')
    meta = dict(sqlite_reader=version,sqlite_builder=sqlite3.sqlite_version,
                python=platform.python_version(),os=platform.system(),macos=platform.mac_ver()[0],
                sha256=sha256(block).hexdigest())
    (out/'versions.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(meta)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    capture(p.parse_args().output)
