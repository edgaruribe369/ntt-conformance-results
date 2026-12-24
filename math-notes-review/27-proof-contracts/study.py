"""Reproducible summary tables, archive witnesses and proof lengths."""
from bisect import bisect_left
import csv
from functools import cache
from hashlib import sha256
import heapq
from io import StringIO
import json
from pathlib import Path
from contracts import solve, output
from universal import universal, budgeted, perfect

ROOT = Path(__file__).resolve().parent
N = 441
MENU = json.loads((ROOT/'example.json').read_text())['menu']


def manifest():
    data = (ROOT/'manifest.txt').read_bytes()
    if sha256(data).hexdigest()!='6f9d71c0cd92e8e1a6260d1599b06f9e2e3e156763be7830a5544f3a0cca7864':
        raise ValueError('unexpected manifest')
    return data.splitlines()


def layouts():
    return {'up64':solve(N,[MENU[3]]),'six':solve(N,MENU),
            'every':universal(N,64),'plus16':universal(N,64,16),
            'plus17':universal(N,64,17)}


def left(w):
    return 1 << ((w-1).bit_length()-1)


def blocks(widths):
    i = 0
    for w in widths:
        yield i,w
        i += w


def witness_order(widths):
    queue = [(-(w-1).bit_length(),i,w) for i,w in blocks(widths)]
    heapq.heapify(queue)
    order = []
    while queue:
        _,i,w = heapq.heappop(queue)
        while w>1:
            a = left(w)
            heapq.heappush(queue,(1-(w-a-1).bit_length(),i+a,w-a))
            w = a
        order.append(i)
    return order


def helpers(widths,ids):
    def hit(i,w):
        j = bisect_left(ids,i)
        return j<len(ids) and ids[j]<i+w
    def walk(i,w):
        if not hit(i,w):
            yield i,w
        elif w>1:
            a = left(w)
            yield from walk(i,a)
            yield from walk(i+a,w-a)
    for i,w in blocks(widths):
        if hit(i,w):
            yield from walk(i,w)


def jobs():
    for name,c in layouts().items():
        widths = list(c.widths())
        order = witness_order(widths)
        assert sorted(order)==list(range(N))
        for k in range(1,N+1):
            ids = sorted(order[:k])
            proof = list(helpers(widths,ids))
            assert len(proof)==c.worst(k,'exact')[0]
            yield name,widths,k,ids,proof


def table(rows):
    buf = StringIO()
    csv.writer(buf,lineterminator='\n').writerows(rows)
    return buf.getvalue()


def observations():
    return table([('layout','slots','records','helper_bytes')]+[
        (name,len(widths),k,len(proof)*32) for name,widths,k,_,proof in jobs()])


def sweep():
    rows = [('extra_digests','six_slots','universal_slots','universal_split_counts')]
    for d in range(33):
        single = solve(N,[(k,b+d,u) for k,b,u in MENU])
        c = universal(N,64,d)
        rows.append((d,single.slots,c.slots,' '.join(map(str,c.splits))))
    return table(rows)


def large():
    rows = [('height','individual_slots','fixed_slots','ratio','profile_from_root')]
    for h,m in [(3,4),(10,64)]+[(i,i*i) for i in (16,20,24,32,40,48,64,96,128)]:
        cost,z = perfect(h,m)
        rows.append((h,m,cost,'%.6f'%(cost/m),' '.join(map(str,z))))
    return table(rows)


def curve():
    e = budgeted(N,64)
    choices = layouts()
    rows = [('batch','individual_optimum',*choices)]
    for k in range(1,N+1):
        rows.append((k,min(v+k*t for t,v in enumerate(e)),
                     *[layout.worst(k)[0] for layout in choices.values()]))
    return table(rows)


def exports():
    return {'slack.csv':sweep(),'large.csv':large(),'contracts.csv':curve(),
            'solution.json':json.dumps(output(N,MENU,True),indent=2)+'\n'}


if __name__ == '__main__':
    print(sweep(),end='')
