"""Offline fixture. Python 3.11+. Only --run imports cryptography (50.0.2 tested).

--run writes fresh CSV to stdout. Each observation uses a fresh temporary
database and randomly generated, disposable keys. No third-party key, data
or service required. No material from the fixture appears in the output.
"""
import argparse
import csv
import os
import platform
from pathlib import Path
import random
import sqlite3
import sys
import tempfile
from time import perf_counter_ns

N, B, BLOCKS = 256, (1, 16, 64, 256), 40
PATH = Path(__file__).with_name("local_trial.csv")
HEADER = ("block", "position", "batch", "records", "commits", "migration_ns",
          "reopened_restore_ns", "verified", "system", "arch", "python", "sqlite", "cryptography")


def orders():
    gen = random.Random(1313)
    for block in range(BLOCKS + 1):
        for position, batch in enumerate(gen.sample(B, len(B)), 1):
            yield block, position, batch  # Block zero warms the library and is discarded.


def trial(batch):
    from cryptography.hazmat.primitives.keywrap import aes_key_wrap, aes_key_unwrap
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / "fixture.sqlite"
        src, dst = os.urandom(32), os.urandom(32)
        db = sqlite3.connect(path)
        try:
            if db.execute("PRAGMA journal_mode=DELETE").fetchone()[0] != "delete":
                raise RuntimeError("journal mode")
            db.execute("PRAGMA synchronous=FULL")
            if db.execute("PRAGMA synchronous").fetchone()[0] != 2:
                raise RuntimeError("synchronous")
            db.executescript("""
                CREATE TABLE catalog(i INTEGER PRIMARY KEY,v INTEGER,k BLOB);
                CREATE TABLE objects(i INTEGER PRIMARY KEY,n BLOB,c BLOB);
            """)
            original = []
            with db:
                for i in range(N):
                    key, nonce, p = os.urandom(32), os.urandom(12), os.urandom(4096)
                    c = AESGCM(key).encrypt(nonce, p, i.to_bytes(8, "big"))
                    original.append(p)
                    db.execute("INSERT INTO catalog VALUES(?,1,?)", (i, aes_key_wrap(src, key)))
                    db.execute("INSERT INTO objects VALUES(?,?,?)", (i, nonce, c))
                del key
            start = perf_counter_ns()
            for lo in range(0, N, batch):
                with db:
                    db.execute("BEGIN IMMEDIATE")
                    rows = db.execute(
                        "SELECT i,k FROM catalog WHERE i>=? AND i<? AND v=1", (lo, lo+batch)
                    ).fetchall()
                    if len(rows) != batch:
                        raise RuntimeError("unexpected old row count")
                    for i, old in rows:
                        k = aes_key_wrap(dst, aes_key_unwrap(src, old))
                        changed = db.execute(
                            "UPDATE catalog SET k=?,v=2 WHERE i=? AND v=1", (k, i))
                        if changed.rowcount != 1:
                            raise RuntimeError("version changed")
            elapsed = perf_counter_ns() - start
        finally:
            db.close()
        del src  # A reference drop, not key erasure.
        start = perf_counter_ns()
        db = sqlite3.connect(path)
        good = 0
        try:
            for i, k, n, c in db.execute(
                    "SELECT i,k,n,c FROM catalog JOIN objects USING(i) WHERE v=2"):
                p = AESGCM(aes_key_unwrap(dst, k)).decrypt(n, c, i.to_bytes(8, "big"))
                if p != original[i]:
                    raise RuntimeError("plaintext differs")
                good += 1
        finally:
            db.close()
        recovery = perf_counter_ns() - start
        if good != N:
            raise RuntimeError("incomplete restore")
        return elapsed, recovery, good


def measure():
    import cryptography
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for block, pos, batch in orders():
        metrics = trial(batch)
        if block:
            writer.writerow([block, pos, batch, N, N//batch, *metrics,
                             platform.system(), platform.machine(), platform.python_version(),
                             sqlite3.sqlite_version, cryptography.__version__])
            sys.stdout.flush()


def figure(values):
    """Render every observed sum. Horizontal offset encodes block order."""
    from math import log2
    lines = [r"\setlength{\unitlength}{1pt}\begin{picture}(409,174)(-24,-17)\footnotesize"]
    def y(ms):
        return 20*log2(ms/2)
    def put(x,y,side,title):
        lines.append(r"\put(%.3f,%.3f){\makebox(0,0)[%s]{%s}}" % (x,y,side,title))
    put(0,150,"l","Combined time (ms, log scale)")
    for t in (2,4,8,16,32,64,128,256):
        lines.append(r"{\color[gray]{0.84}\put(0,%.3f){\line(1,0){345}}}" % y(t))
        put(-5,y(t),"r",str(t))
    lines.append(r"{\color[HTML]{AE4622}\put(0,%.3f){\line(1,0){345}}}" % y(25))
    put(350,y(25),"l",r"{\color[HTML]{AE4622}25 ms}")
    for k,batch in enumerate(B):
        put(39+89*k,-10,"c","Batch %s" % batch)
        for i in range(1,BLOCKS+1):
            t = sum(values[i,batch])/1e6
            lines.append(r"{\color{ink}\put(%.3f,%.3f){\makebox(0,0){\rule{1.9pt}{1.9pt}}}}" %
                         (89*k+2*(i-1),y(t)))
    return "%\n".join(lines+[r"\end{picture}",""])


def check(path=PATH, write=False):
    if not __debug__:
        raise RuntimeError("use normal Python mode")
    with path.open(newline="") as f:
        rows = csv.reader(f)
        assert tuple(next(rows)) == HEADER
        values = {}
        systems = set()
        for row, expected in zip(rows, (o for o in orders() if o[0]), strict=True):
            assert len(row) == len(HEADER)
            block, pos, batch, n, commits, shift, read, good = map(int, row[:8])
            assert (block, pos, batch) == expected and n == good == N
            assert commits * batch == n and min(shift, read) > 0
            values[block, batch] = shift, read
            systems.add(tuple(row[8:]))
    assert len(systems) == 1
    if path == PATH:
        fig = PATH.with_suffix(".tex")
        if write:
            fig.write_text(figure(values))
        else:
            assert fig.read_text() == figure(values)
    print("Platform", *systems.pop())
    print("batch, median shift ms, median reopened restore ms, combined ms (min,median,max), <=25ms")
    from statistics import median
    for j in B:
        x, y = zip(*(values[i, j] for i in range(1, BLOCKS+1)))
        totals = [a+b for a,b in zip(x,y)]
        d = [median(x), median(y), min(totals), median(totals), max(totals)]
        print(j, *("%.3f" % (a / 1e6) for a in d), sum(a <= 25_000_000 for a in totals))
    print("Faster than batch=1 per block, including verification")
    for j in B[1:]:
        ratios = [sum(values[i,1])/sum(values[i,j]) for i in range(1,BLOCKS+1)]
        print(j, sum(q>1 for q in ratios), "median ratio %.3f" % median(ratios))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--run", action="store_true")
    group.add_argument("--check", type=Path, nargs="?", const=PATH)
    group.add_argument("--figure", action="store_true")
    args = parser.parse_args()
    if args.run:
        measure()
    elif args.figure:
        check(write=True)
    else:
        check(args.check)
