"""Systematic rectangle witnesses for missing report readings. Standard library only.

m,n are the dimensions after dropping one row and one column. Each binary
signature is an integer mask, with bit 0 the first auxiliary reading. Use
encode() on the row-major interior. The decoder assumes accurate receipts
and marks missing readings with None. It handles at most three unknown cells.
"""
from itertools import combinations
from math import comb


def length(count, weight):
    """Minimum bits for count distinct labels of weight at least weight."""
    if count < 1 or weight < 0:
        raise ValueError("invalid label family")
    p = weight
    while (1 << p) - sum(comb(p, j) for j in range(weight)) < count:
        p += 1
    return p


def split(m, n):
    """Choose a two-erasure stripe construction. Prefer fewer row bits on ties."""
    if min(m, n) < 1:
        raise ValueError("empty table")
    return min((length(m, a) + length(n, 2-a), length(m, a), a)
               for a in range(3))


def odd_bound(d):
    """Sharp three-loss cost when checks can use any binary support."""
    p = 1
    while (1 << (p-1)) - p < d:
        p += 1
    return p


def odd_split(m, n):
    """Odd labels on one side, nonzero even labels on the other."""
    a,b = (m-1).bit_length(),(n-1).bit_length()
    if n == 1 << b and m != 1 << a:
        return a+1,b+1,False
    return a+1,b+1+int(n == 1 << b),True


def signatures(m=4, n=4, losses=2):
    """Return (number of auxiliary readings, row-major signature masks)."""
    if losses == 2:
        p, k, a = split(m, n)
        rows = [x for x in range(1 << k) if x.bit_count() >= a][:m]
        cols = [x for x in range(1 << (p-k)) if x.bit_count() >= 2-a][:n]
    elif losses == 3 and min(m,n) >= 2:
        k, l, odd_rows = odd_split(m,n)
        p = k+l
        rows = [x for x in range(1, 1 << k) if x.bit_count() % 2 == odd_rows][:m]
        cols = [x for x in range(1, 1 << l) if x.bit_count() % 2 != odd_rows][:n]
    else:
        raise ValueError("use two or three losses with at least two rows and columns")
    return p, tuple(x | (y << k) for x in rows for y in cols)


def rectangles(m, n, p, labels):
    """Return zero-based row and column index tuples of each reading."""
    if len(labels) != m*n or any(x < 0 or x >= 1 << p for x in labels):
        raise ValueError("invalid signatures")
    out = []
    for t in range(p):
        support = {divmod(i,n) for i,v in enumerate(labels) if v >> t & 1}
        rows = tuple(sorted({i for i,j in support}))
        cols = tuple(sorted({j for i,j in support}))
        if not support or support != {(i,j) for i in rows for j in cols}:
            raise ValueError("empty or nonrectangular support")
        out.append((rows, cols))
    return tuple(out)


def encode(cells, p, labels):
    if len(cells) != len(labels) or any(type(x) is not int or x < 0 for x in cells):
        raise ValueError("expected nonnegative row-major counts")
    return tuple(cells) + tuple(sum(x for x,l in zip(cells,labels) if l >> t & 1)
                                for t in range(p))


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j * x * det([row[:j]+row[j+1:] for row in rows[1:]])
               for j,x in enumerate(rows[0]) if x)


def decode(received, p, labels):
    """Use an integer minor and verify all surviving readings."""
    k = len(labels)
    if len(received) != k+p or any(
            x is not None and (type(x) is not int or x < 0) for x in received):
        raise ValueError("expected a fixed-length list of counts or None")
    missing = [i for i in range(k) if received[i] is None]
    if len(missing) > 3:
        raise ValueError("small-minor decoder takes at most three unknown cells")
    cells = [0 if x is None else x for x in received[:k]]
    known = encode(cells,p,labels)
    checks = [t for t in range(p) if received[k+t] is not None]
    for subset in combinations(checks,len(missing)):
        mat = [[(labels[i] >> t) & 1 for i in missing] for t in subset]
        denominator = det(mat)
        if not denominator:
            continue
        rhs = [received[k+t]-known[k+t] for t in subset]
        for j,i in enumerate(missing):
            numerator = det([row[:j]+[z]+row[j+1:] for row,z in zip(mat,rhs)])
            if numerator % denominator or numerator // denominator < 0:
                raise ValueError("invalid count")
            cells[i] = numerator // denominator
        if any(x is not None and x != y
               for x,y in zip(received,encode(cells,p,labels))):
            raise ValueError("inconsistent observations")
        return tuple(cells)
    raise ValueError("rank deficient")


def verify_patterns(losses):
    """Verify data-independent unit minors, then actually recover an example."""
    p, labels = signatures(4,4,losses)
    assert len(rectangles(4,4,p,labels)) == p
    cells = tuple((7*i*i+5*i+3)%23 for i in range(16))
    message = encode(cells,p,labels)
    counts = []
    for d in range(losses+1):
        seen = 0
        for removed in combinations(range(16+p), d):
            observed = list(message)
            for i in removed:
                observed[i] = None
            unknown = [i for i in removed if i < 16]
            checks = [j for j in range(p) if j+16 not in removed]
            assert any(abs(det([[(labels[i] >> t) & 1 for i in unknown]
                                for t in subset])) == 1
                       for subset in combinations(checks,len(unknown)))
            assert decode(observed,p,labels) == cells
            seen += 1
        assert seen == comb(16+p,d)
        counts.append(seen)
    print("Loss limit, auxiliary readings, patterns by size, total:",
          losses, p, counts, sum(counts))
    print("Rectangle index sets:",rectangles(4,4,p,labels))


def separated(words):
    return all((x ^ y).bit_count() >= 2 for x,y in combinations(words,2))


def classify_five():
    """Exhaust all five-check designs up to row and column permutations."""
    # Each membership word must contain four distinct subsignatures
    # of weight at least two, requiring at least three available bits.
    masks = [x for x in range(32) if x.bit_count() >= 3]
    valid = set()
    for rows in combinations(masks,4):
        viable = []
        for y in masks:
            labels = {x & y for x in rows}
            if len(labels)==4 and all(z.bit_count() >= 2 for z in labels):
                viable.append(y)
        for cols in combinations(viable,4):
            labels = {x & y for x in rows for y in cols}
            if len(labels)==16:
                sizes = sorted(sum(z >> t & 1 for z in labels) for t in range(5))
                assert sizes == [8,8,12,12,12] and 31 in labels
                valid.add((rows,cols))
    expected = set()
    for i,j in combinations(range(5),2):
        short = (1 << i) | (1 << j)
        long = 31 ^ short
        rows = tuple(x for x in masks if x & long == long)
        cols = tuple(y for y in masks if y & short == short and (y & long).bit_count() >= 2)
        expected.update([(rows,cols),(cols,rows)])
    assert valid == expected and len(valid) == 20
    print("Five-check families up to row/column permutations:",len(valid))


def exclude_six():
    """Enumerate possible four-row masks, then compatible four-column masks."""
    masks = [x for x in range(64) if x.bit_count() >= 4]
    considered = compatible = survivors = 0
    for rows in combinations(masks,4):
        if not separated(rows):
            continue
        considered += 1
        viable = []
        for y in masks:
            labels = [x & y for x in rows]
            if min(z.bit_count() for z in labels) >= 3 and separated(labels):
                viable.append(y)
        for cols in combinations(viable,4):
            if not separated(cols):
                continue
            compatible += 1
            if separated([x & y for x in rows for y in cols]):
                survivors += 1
    assert (considered,compatible,survivors) == (2840,450,0)
    print("Six-check screening, row families / candidate pairs / survivors:",
          considered,compatible,survivors)


def main():
    for m in range(2,65):
        for n in range(2,65):
            p,k,a = split(m,n)
            lower = length(m*n,2)
            x,y,odd_rows = odd_split(m,n)
            assert odd_bound(m*n) <= x+y <= odd_bound(m*n)+2
            assert lower <= p <= lower+1
            if (m & (m-1)) == (n & (n-1)) == 0 and max(m,n) >= 4:
                assert p == lower == (m*n).bit_length()
    for m in range(2,10):
        for n in range(2,10):
            p, labels = signatures(m,n)
            rectangles(m,n,p,labels)
            assert len(set(labels)) == m*n and min(v.bit_count() for v in labels) >= 2
            p, labels = signatures(m,n,3)
            rectangles(m,n,p,labels)
            assert separated(labels)
            assert all(v.bit_count() >= 3 and v.bit_count() % 2 for v in labels)
    # The only possible p=3, 2x2 label set has three cells in each check.
    assert [x for x in range(8) if x.bit_count() >= 2] == [3,5,6,7]
    assert 3 not in {i*j for i in (1,2) for j in (1,2)}
    classify_five()
    verify_patterns(2)
    verify_patterns(3)
    exclude_six()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
