"""Replay saved metadata and the discrete game. No cryptographic calls."""
import csv
from pathlib import Path
import sys
import io
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from planner import capacity, design, least_writes
from scenarios import FIELDS, plans, trials, size, CAPS, N, A, B, C
from verify_math import run

ROOT = Path(__file__).resolve().parent


def replay(folder):
    with (folder/'observations.csv').open(newline='') as stream:
        rows = csv.reader(stream)
        assert tuple(next(rows)) == FIELDS
        count = matches = payload = exits = starts = 0
        for name, grants in plans().items():
            totals = []
            for label, expected in trials(grants):
                start = total = 0
                for j, (b, k) in enumerate(zip(grants, expected)):
                    x, y, *v = next(rows)
                    assert (x,y) == (name,label)
                    slot, lo, hi, after, opened, volume, rc, seen = map(int,v)
                    assert (slot,lo,hi,seen) == (j,start,start+b,start+b)
                    assert 0 < b <= CAPS[j]
                    assert after == opened == k and 0 <= k <= b
                    assert rc == (73 if k < b else 0)
                    assert volume == sum(size(i) for i in range(start,start+k))
                    count += 1
                    matches += k
                    payload += volume
                    exits += int(rc==73)
                    starts += int(rc==73 and not k)
                    total += k
                    start = hi
                totals.append(total)
            assert totals[0] == sum(grants)
            assert [totals[i] for i in (1,2,4)] == [
                capacity(grants,m) for m in (A,B,C)]
            print(name,totals)
        assert next(rows,None) is None
        print('workers, exits, zero-progress exits, matches, bytes:',
              count, exits, starts, matches, payload)
        assert (count, exits, starts) == (300,90,50)
        assert (matches, payload) == (31496,18660669)


def boundary_checks():
    for args in [(1, [1], []), (0, [1], [[]]), (2, [1,True], [[]]),
                 (1, [-1], [[]]), (1, [1], [[0.25]]), (1, [1], [[-1]])]:
        try:
            design(*args)
        except ValueError:
            continue
        raise AssertionError('accepted invalid input')
    assert design(1,[1],[[]])['reserve'] == 1
    assert least_writes(1,1,[0]) is None
    assert least_writes(1,1,[1]) == 1
    assert design(10**30,[10**30]*4,[[0,0]])['reserve'] == 2*10**30

    # Mutate only copies of the nonsecret metadata in a disposable directory.
    rows = (ROOT/'data'/'observations.csv').read_text().splitlines()
    bad = [rows[:-1], rows + rows[1:2], [rows[0],rows[1],rows[1],*rows[2:]]]
    for j in range(2,len(FIELDS)):
        items = rows[1].split(',')
        items[j] = str(int(items[j])+1)
        bad.append([rows[0],','.join(items),*rows[2:]])
    with TemporaryDirectory() as s:
        for changed in bad:
            (Path(s)/'observations.csv').write_text(chr(10).join(changed)+chr(10))
            try:
                with redirect_stdout(io.StringIO()):
                    replay(Path(s))
            except (AssertionError, StopIteration):
                continue
            raise AssertionError('invalid run accepted')
    print('rejected altered reports:',len(bad))


def tables():
    for w in (6,8,10,12,14,15,16,20,24,32):
        costs = [design(N,[N]*w,[f])['reserve'] for f in (A,B,C)]
        print('writes', w, costs)
    for r in (1090,1370,1500,1700,1800,2100):
        print('reserve',r,[least_writes(N,r,f) for f in (A,B,C)])
    # Small inversion and rounding examples from the text.
    assert design(10,[10]*5,[[0,0]])['reserve'] == 18
    assert design(N,CAPS,[A,B])['reserve'] == 1697
    assert design(N,CAPS,[C])['reserve'] == 2122
    assert design(1091,CAPS,[C])['status'] == 'infeasible'


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    replay(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'data')
    tables()
    boundary_checks()
    run()
    print('All Paper 21 checks passed.')

