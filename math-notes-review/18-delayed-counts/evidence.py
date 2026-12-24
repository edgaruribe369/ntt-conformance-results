"""Compare exact online decisions against all legal local evidence subsets.

Keep one representative per candidate row set and solver branch. Also
check the verdict under the abstract and binary counter fields separately.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from model import W,R
from replay import encode,ROWS
from lift import reduced


def states(w,columns):
    groups={}
    for mask in product((0,1),repeat=4):
        kinds=[k for k,i in zip('BECF',mask) if i]
        for x in ROWS[w]:
            info=tuple((k,encode(k,x) if k!='C' else tuple(encode(k,x)[j] for j in columns))
                       for k in kinds)
            groups.setdefault(info,set()).add(x)
    reps={}
    for info,xs in groups.items():
        key=tuple(sorted(xs)),any(k in ('C','F') for k,data in info)
        example=min(xs)
        reps[key]={(w,k):encode(k,example) for k,data in info}
    return [(xs,store) for (xs,branch),store in reps.items()]


@lru_cache(maxsize=None)
def direct(classes):
    totals=set()
    for rows in product(*classes):
        totals.add(sum(max(0,r-sum(values)) for values,r in zip(zip(*rows),R)))
    return ('fail' if min(totals)>0 else 'pass' if max(totals)==0 else 'pending'),min(totals)


def test(cols):
    options=[states(w,cols) for w in W]
    counts=Counter()
    for combination in product(*options):
        sets,fragments=zip(*combination)
        store={k:v for block in fragments for k,v in block.items()}
        correct=direct(sets)
        assert reduced(store,cols)==correct
        counts[correct[0]]+=1
    print(cols,[len(x) for x in options],sum(counts.values()),dict(counts),flush=True)
    return sum(counts.values())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    assert sum(test(cols) for cols in ((0,),(1,),(0,1)))==101331
