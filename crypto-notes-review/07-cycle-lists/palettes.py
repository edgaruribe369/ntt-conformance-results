"""Test the two-stage rule on a single cyclic component with two mark types."""
from itertools import product
from math import prod
from cycles import gaps, h, extremes

# Unmarked list, and two types of restricted list.
LISTS = ((1,2,3),(1,2),(2,3))


def completions(word):
    total=0
    for first in LISTS[word[0]]:
        counts = {first:1}
        for symbol in word[1:]:
            counts = {u: sum(v for c,v in counts.items() if u!=c)
                      for u in LISTS[symbol]}
        total += sum(v for c,v in counts.items() if c!=first)
    return total


def compare(m):
    result={}
    for word in product(range(3),repeat=m):
        a,b=word.count(1),word.count(2)
        if not a or not b: continue
        mask=sum(1<<i for i,c in enumerate(word) if c)
        ds=gaps(tuple(range(m)),mask)
        homogeneous=prod(h(v,3,2) for v in ds)+(-1)**m
        compatible=homogeneous==extremes(m,a+b,3,2)[1]
        scores=result.setdefault((a,b), [(-1,()),(-1,())])
        v=completions(word)
        if v>scores[0][0]: scores[0]=(v,word)
        if compatible and v>scores[1][0]: scores[1]=(v,word)
    return result


if __name__=='__main__':
    for m in range(3,6):
        for k,v in sorted(compare(m).items()):
            if v[0][0]>v[1][0]:
                print(m,k,v)
                break
    if compare(4)[(1,1)] != [(9,(0,0,1,2)),(7,(0,1,0,2))]:
        raise AssertionError("four-position comparison failed")
    if [p[0] for p in compare(5)[(1,1)]] != [15,13]:
        raise AssertionError("five-position comparison failed")
