"""Reproducible manifest workloads, digest counts, and finite-population means."""
from pathlib import Path
from math import comb
from fractions import Fraction
from hashlib import sha256
from functools import cache
from bisect import bisect_left
from itertools import accumulate
from statistics import mean
from io import StringIO
import csv
from planner import left, plan, curve, equalize, spectrum

ROOT = Path(__file__).resolve().parent
N = 441
LABEL = b'ArchiveLab-v1\x00'


def manifest():
    raw = (ROOT/'manifest.txt').read_bytes()
    assert sha256(raw).hexdigest() == '6f9d71c0cd92e8e1a6260d1599b06f9e2e3e156763be7830a5544f3a0cca7864'
    values = raw.splitlines()
    assert len(values) == N
    return values


def digest_index(records):
    @cache
    def digest(i, n):
        if n == 1:
            return sha256(b'\x00'+records[i]).digest()
        a = left(n)
        return sha256(b'\x01'+digest(i,a)+digest(i+a,n-a)).digest()
    return digest


def ranges(widths):
    return zip(accumulate(widths,initial=0),widths)


def helpers(widths, indices):
    def walk(i,n):
        j = bisect_left(indices,i)
        if j == len(indices) or indices[j] >= i+n:
            yield i,n
        elif n > 1:
            a = left(n)
            yield from walk(i,a)
            yield from walk(i+a,n-a)
    for i,n in ranges(widths):
        j = bisect_left(indices,i)
        if j < len(indices) and indices[j] < i+n:
            yield from walk(i,n)


def expected(widths,k):
    n = sum(widths)
    @cache
    def miss(w):
        return Fraction(comb(n-w,k),comb(n,k))
    @cache
    def block(w):
        if w == 1:
            return 0
        a = left(w)
        return miss(a)+miss(w-a)-2*miss(w)+block(a)+block(w-a)
    return sum(block(w) for w in widths)


def layouts():
    return {'root': (N,), 'widest': equalize(N,64),
            **{f'D{d}':plan(N,64,64,limit=d)[1] for d in (3,4,5,6,7)}}


def batches(widths):
    order = [i for _,i in spectrum(widths)]
    for k in (1,8,32,64,128,256,441):
        yield 'extreme',k,sorted(order[:k])
    for lo in range(N-64+1):
        yield 'window',lo,list(range(lo,lo+64))
    for j in range(128):
        def score(i):
            return sha256(f'archive-lab:{j}:{i}'.encode('ascii')).digest()
        yield 'spread',j,sorted(sorted(range(N),key=score)[:64])


def table(rows):
    f = StringIO()
    w = csv.writer(f,lineterminator='\n')
    w.writerows(rows)
    return f.getvalue()


def report():
    rows = [['layout','slots','k1','k8','k32','k64','k128','k256',
             'uniform_mean64','window_mean64','window_max64','spread_mean64','spread_max64']]
    for name,widths in layouts().items():
        worst = curve(widths)
        counts = {'window': [], 'spread': []}
        for tag,j,ids in batches(widths):
            count = len(list(helpers(widths,ids)))
            if tag == 'extreme':
                assert count == worst[len(ids)]
            else:
                counts[tag].append(count)
        rows.append([name, len(widths), *(worst[i] for i in [1,8,32,64,128,256]),
                     '%.4f'%float(expected(widths,64)),
                     *[x for xs in counts.values() for x in ('%.4f'%mean(xs),max(xs))]])
    return table(rows)


def regimes():
    rows = [['slots','batch','no_cache','widest','minimax','singleton','threshold','up_to']]
    base = curve([N])
    for m in [1,4,8,16,32,64,128,256]:
        balanced = curve(equalize(N,m))
        for k in range(1,N+1):
            c, sizes, t = plan(N,m,k)
            rows.append([m,k,base[k],balanced[k],c,max((s-1).bit_length() for s in sizes),
                         t,plan(N,m,k,True)[0]])
    return table(rows)


if __name__ == '__main__':
    print(report())
    print('root',digest_index(manifest())(0,N).hex())
