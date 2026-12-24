"""Check the 28 rectangle reports directly against the 25 unknown cell counts.

Only the standard library is needed. No parity representation, design generator
or primary solver is needed to derive the thresholds. Compare them to the saved CSV. Bit 0 names writer or reader zero.
"""
from collections import Counter
import csv
from itertools import combinations, product
from math import comb, gcd
from pathlib import Path

MASKS = (
    (1,31),(2,31),(4,31),(8,31),(16,31),(31,1),(31,2),(31,4),(31,8),
    (3,26),(9,13),(20,18),(20,25),(24,16),(14,7),(22,10),(18,17),(25,17),
    (19,28),(16,12),(26,25),(10,3),(12,22),(17,19),(10,21),(25,20),(12,7),(5,2)
)
ROWS = tuple(tuple((u >> i) & (v >> j) & 1 for i,j in product(range(5),repeat=2))
             for u,v in MASKS)
WIDTH = 25
CAP = 64


def observed():
    """Read the eligibility flags directly, checking identity coverage first."""
    records = set()
    failures = [0]*WIDTH
    with (Path(__file__).parent/'lab'/'observations.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            w,r,k = (int(row[field]) for field in ('writer','reader','case'))
            assert (w,r,k) not in records
            records.add((w,r,k))
            assert row['authenticated']==row['exact']=='1' and row['eligible'] in ('0','1')
            failures[5*w+r] += int(row['eligible']=='0')
    assert records == set(product(range(5),range(5),range(CAP)))
    assert sum(failures)==306
    return failures


def triangular(loss):
    """Bareiss elimination with row pivoting, skipping free columns.

    Each new trailing entry is a bordered minor. In a square full-rank
    case the last pivot, corrected for row swaps, is the determinant.
    """
    a = [list(v) for i,v in enumerate(ROWS) if i not in loss]
    height = len(a)
    prev = sign = 1
    pivots = []
    for j in range(WIDTH):
        k = len(pivots)
        if k == height:
            break
        if not a[k][j]:
            found = next((i for i in range(k+1,height) if a[i][j]),None)
            if found is None:
                continue
            sign = -sign
            a[found],a[k] = a[k],a[found]
        p = a[k]
        v = p[j]
        pivots.append(j)
        for i in range(k+1,height):
            b = a[i]
            c = b[j]
            if not c and v==prev:
                continue
            b[j] = 0
            if prev==1:
                for h in range(j+1,WIDTH):
                    b[h] = v*b[h]-c*p[h]
            else:
                for h in range(j+1,WIDTH):
                    b[h] = (v*b[h]-c*p[h])//prev
        prev = v
    assert len(pivots)==height, ('rank defect',loss)
    return a,pivots,sign*prev


def direction(loss):
    """Solve from the triangular rows using the last pivot as a common scale."""
    a,pivots,scale = triangular(loss)
    missing, = set(range(WIDTH))-set(pivots)
    x = [0]*WIDTH
    x[missing] = abs(scale)
    for i in reversed(range(len(pivots))):
        j = pivots[i]
        row = a[i]
        z = 0
        for h in range(j+1,WIDTH):
            z -= row[h]*x[h]
        x[j],remainder = divmod(z,row[j])
        assert not remainder
    g = gcd(*x)
    u = tuple(v//g for v in x)
    assert gcd(*u)==1
    # Check this direction in the original counter coordinates.
    changed = tuple(i for i,report in enumerate(ROWS) if sum(
        t for t,bit in zip(u,report) if bit))
    assert changed == loss
    return u


def reach(x,u):
    """Largest nonnegative integer c with x+c*u still in the count box."""
    return min((CAP-b)//v if v>0 else b//(-v) for b,v in zip(x,u) if v)


def increments(values,total):
    """Return adjacent differences by row, anchoring at 0 and total."""
    out = []
    for i in range(0,25,5):
        row = (0,*values[i:i+5],total)
        out.extend(b-a for a,b in zip(row,row[1:]))
    return tuple(out)


def ordered_stats(x,u):
    """When each row is cumulative, each set of six increments sums to CAP.

    A difference v of two histograms of size CAP is feasible iff v sums
    to zero and its positive part has mass at most CAP. Add identical
    surplus counts to its two disjoint parts for the reverse implication.
    """
    y = increments(x,CAP)
    v = increments(u,0)
    assert min(y)>=0 and gcd(*v)==1
    cost = max(sum(max(t,0) for t in v[i:i+6]) for i in range(0,30,6))
    forward = reach(y,v)
    back = reach(y,tuple(-t for t in v))
    return cost,forward+back+1


def direct():
    determinants = Counter(abs(triangular(loss)[2]) for loss in combinations(range(28),3))
    assert sum(determinants.values())==comb(28,3) and min(determinants)>0
    print('Maximal minors checked, distinct magnitudes, min and max, unit minors:',
          sum(determinants.values()),len(determinants),min(determinants),
          max(determinants),determinants[1],flush=True)
    assert (len(determinants),min(determinants),max(determinants),determinants[1])==(535,1,1288,20)
    x = observed()
    histogram = Counter()
    alternatives = Counter()
    directions = Counter()
    examples = {}
    ordered = Counter()
    ordered_fibers = Counter()
    with Path(__file__).with_name('losses.csv').open(newline='') as f:
        rows = csv.reader(f)
        next(rows)
        expected = [tuple(map(int,row)) for row in rows]
    assert len(expected)==comb(28,4)
    biggest = set()
    for loss in combinations(range(28),4):
        u = direction(loss)
        magnitude = max(map(abs,u))
        forward = reach(x,u)
        back = reach(x,tuple(-v for v in u))
        unique_all = magnitude>CAP
        unique_here = forward+back==0
        assert unique_here or not unique_all
        cost,size = ordered_stats(x,u)
        assert (*loss,magnitude,cost)==expected[sum(directions.values())]
        assert cost>=magnitude and 1<=size<=forward+back+1
        ordered[cost>CAP,size==1] += 1
        ordered_fibers[size] += 1
        if forward+back==CAP:
            biggest.add(loss)
        histogram[magnitude] += 1
        alternatives[forward+back+1] += 1
        directions[unique_all,unique_here] += 1
        examples.setdefault((unique_all,unique_here),(loss,magnitude,u,forward,back))
    assert sum(histogram.values())==comb(28,4)
    print('Four losses, minimum and maximum norm:',sum(histogram.values()),min(histogram),max(histogram))
    print('Counts keyed by (unique throughout box, unique on observed matrix):',dict(directions))
    print('Observed fiber sizes and frequencies:',dict(sorted(alternatives.items())))
    print('Largest observed fiber, zero-based losses:',sorted(biggest))
    assert (min(histogram),max(histogram),len(biggest))==(1,1150,3)
    assert directions=={(True,True):11137,(False,True):8401,(False,False):937}
    assert alternatives[1]==19538
    print('With cumulative rows, (unique throughout, unique on observations):',dict(ordered))
    print('With cumulative rows, observed fiber sizes:',dict(sorted(ordered_fibers.items())))
    assert ordered=={(True,True):15633,(False,True):4487,(False,False):355}
    assert ordered_fibers[1]==20120 and max(ordered_fibers)==47
    for key,example in sorted(examples.items()):
        print(key,'zero-based losses, norm, direction, forward and back:',example)
    return determinants,histogram,alternatives,directions


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    direct()
