"""Build the public fixture in temporary storage. Run from a full series checkout."""
import csv
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P = 4096
N = 128
SOURCES = [
    ('20-interop-matrices/losses.csv', 'loss', 'a int,b int,c int,d int,plain int,ordered int'),
    ('22-signed-approvals/results.csv', 'approvals',
     'id int,radius int,low int,high int,status text,x int,y int'),
    ('24-archive-proofs/observations.csv', 'proofs',
     'layout text,workload text,trial int,records int,helpers int')
]


def make(path):
    db = sqlite3.connect(path)
    db.execute('pragma page_size=4096')
    try:
        with db:
            for source,name,fields in SOURCES:
                db.execute(f'create table {name}({fields})')
                with (ROOT.parents[1]/source).open(newline='') as f:
                    reader = csv.reader(f)
                    args = ','.join('?' for _ in next(reader))
                    db.executemany(f'insert into {name} values ({args})',reader)
        size = db.execute('pragma page_count').fetchone()[0]
        assert size <= N and db.execute('pragma integrity_check').fetchone() == ('ok',)
        return size
    finally:
        db.close()
