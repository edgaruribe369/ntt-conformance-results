"""Recompute all SQL answers from source CSVs and all layout counts without SQLite."""
import csv
from itertools import groupby, accumulate
from capture import expected, NAMES, ROOT, N, P


def rows(file):
    with (ROOT/file).open(newline='') as f:
        return list(csv.DictReader(f))


def numbers(file):
    return [tuple(map(int,r.values())) for r in rows(file)]


def check():
    correct = [(q,*out) for q,out in enumerate(expected())]
    assert numbers('answers.csv') == correct and len(correct)==384
    raw = numbers('reads.csv')
    assert len(raw) == 2075 and sum(n==100 for _,_,n in raw)==384
    traces = {}
    for j,kind in enumerate(NAMES):
        seq = [(q%128,i,n) for q,i,n in raw if q//128==j]
        assert all(i%P==0 and 0<=i<N*P and n in (100,P) for _,i,n in seq)
        assert numbers(kind+'.csv')==[(q,i//P,i//P+1) for q,i,n in seq]
        assert [q for q,_ in groupby(seq,key=lambda x:x[0])]==list(range(128))
        for q,g in groupby(seq,key=lambda x:x[0]):
            calls = [(o,n) for _,o,n in g]
            assert calls[:2]==[(0,100),(0,P)]
            assert calls==sorted(calls) and all(n==P for _,n in calls[1:])
        traces[kind] = seq
    expected_rows = {}
    for r in rows('../layouts.csv'):
        widths = list(map(int,r['layout'].split()))
        assert sum(widths)==N and 0<min(widths)<=max(widths)<=16
        starts = list(accumulate(widths,initial=0))
        for kind,calls in traces.items():
            full = []
            unique = []
            peaks = []
            for q,g in groupby(calls,key=lambda x:x[0]):
                batch = [next(i for i,(x,y) in enumerate(zip(starts,starts[1:]))
                              if x*P<=o<y*P) for _,o,n in g]
                full.extend(batch)
                assert batch==sorted(batch)
                unique.extend(sorted(set(batch)))
                peaks.append(sum(widths[i]*P for i in set(batch)))
            for mode,ids in [('call',full),('last',unique),('query',unique)]:
                amount = sum(P*widths[j]+16 for j in ids)
                if mode=='call':
                    assert amount==int(r[kind+'_bytes'])
                peak = max(peaks) if mode=='query' else max(P*widths[j] for j in ids)
                expected_rows[r['design'],mode,kind] = (len(calls),sum(n for _,_,n in calls),
                                                       len(ids),amount,peak)
    results = rows('lab.csv')
    assert len(results)==len(expected_rows)==81
    for result in results:
        a,b,c,*metrics = result.values()
        assert tuple(map(int,metrics)) == expected_rows.pop((a,b,c))
    assert not expected_rows
    sums = tuple(sum(int(r[k]) for r in results) for k in ('calls','returned','opens','bytes'))
    assert sums==(56025,188047872,37353,928763536)
    print('384 aggregate queries checked from CSV, 81 VFS result rows checked',sums)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    check()
