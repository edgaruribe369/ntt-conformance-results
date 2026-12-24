"""Independent certificate of the reported seven-batch placement bounds.

Read saved thresholds, test two constructive partitions, and exclude each
next capacity with an exact-cover search using bitsets of compatible groups.
"""
from pathlib import Path
from itertools import combinations
import csv

LAYOUTS=(
    ((3,7,12,18),(1,11,13,24),(10,19,20,26),(4,8,9,22),
     (6,16,17,21),(5,23,25,27),(0,2,14,15)),
    ((3,7,12,26),(1,11,24,25),(0,13,14,19),(4,15,20,22),
     (16,17,18,27),(2,6,9,23),(5,8,10,21)))
LIMITS=(243,520)


def check(model):
    with Path(__file__).with_name('losses.csv').open() as f:
        reader=csv.reader(f)
        next(reader)
        rows=[tuple(map(int,r)) for r in reader]
    assert [r[:4] for r in rows]==list(combinations(range(28),4))
    threshold={r[:4]:r[4+model] for r in rows}
    layout=LAYOUTS[model]
    assert sorted(sum(layout,()))==list(range(28))
    limit=LIMITS[model]
    assert min(threshold[e] for e in layout)==limit+1
    usable=[e for e,x in threshold.items() if x>limit+1]
    containing=[0]*28
    for j,e in enumerate(usable):
        for i in e:
            containing[i]|=1<<j
    bad=[]
    for e in usable:
        a,b,c,d=e
        bad.append(containing[a]|containing[b]|containing[c]|containing[d])
    calls=0
    def cover(indices,candidates):
        nonlocal calls
        calls+=1
        if not indices:
            return True
        # No pruning other than covering each remaining item exactly once.
        choices=min((candidates&containing[i] for i in indices),key=int.bit_count)
        while choices:
            j=(choices&-choices).bit_length()-1
            if cover(indices.difference(usable[j]),candidates&~bad[j]):
                return True
            choices^=1<<j
        return False
    assert not cover(set(range(28)),(1<<len(usable))-1)
    print('Verified maximum capacity',limit,'ruled out',limit+1,
          'eligible groups',len(usable),'recursive calls',calls)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    check(0)
    check(1)
