"""Independent subset enumeration, a second block optimizer, and result replay."""
from functools import cache
from itertools import accumulate, combinations_with_replacement
from random import Random
from hashlib import sha256
import csv
import json
from contracts import solve
from study import ROOT, MENU, N, observations, exports, layouts, manifest
from universal import budgeted, universal, perfect


def split(w):
    m = 1
    while m*2<w:
        m *= 2
    return m


@cache
def covers(n):
    out = [(n,)]
    if n>1:
        l = split(n)
        out.extend(a+b for a in covers(l) for b in covers(n-l))
    return out


@cache
def walk(n,mask):
    if n==1 or not mask:
        return 0
    a = split(n)
    l,r = mask % (1<<a), mask>>a
    return int(bool(l)!=bool(r))+walk(a,l)+walk(n-a,r)


def evaluate(c):
    n = sum(c)
    peak = [0]*(n+1)
    for mask in range(1<<n):
        x,u = mask,0
        for w in c:
            u += walk(w,x % (1<<w))
            x >>= w
        k = mask.bit_count()
        peak[k] = max(peak[k],u)
    return {'exact':peak,'upto':list(accumulate(peak,max))}


def tiny():
    rng = Random(827)
    count = sub = compared = 0
    for n in range(1,13):
        outcomes = {c:evaluate(c) for c in covers(n)}
        sub += len(outcomes)*(1<<n)
        def check(menu):
            nonlocal count
            baseline = min(len(c) for c,values in outcomes.items()
                           if all(values[mode][k]<=b for k,b,mode in menu))
            x = solve(n,menu)
            c = tuple(x.widths())
            assert c in outcomes and len(c)==baseline==x.slots
            assert all(outcomes[c][mode][k]<=b for k,b,mode in menu)
            count += 1
        modes = ('exact','upto')
        singles = [(k,b,mode) for k in range(1,n+1) for b in range(n+1) for mode in modes]
        if n <= 6:
            for menu in combinations_with_replacement(singles,2):
                check(menu)
        for _ in range(200):
            check(rng.choices(singles,k=rng.randrange(0,8)))
        for m in range(1,n+1):
            for mode in modes:
                envelope = [min(v[mode][k] for c,v in outcomes.items() if len(c)<=m)
                            for k in range(n+1)]
                for slack in range(n+1):
                    baseline = min(len(c) for c,v in outcomes.items()
                                   if all(x<=y+slack for x,y in zip(v[mode],envelope)))
                    x = universal(n,m,slack)
                    c = tuple(x.widths())
                    assert x.slots==len(c)==baseline
                    assert all(i<=j+slack for i,j in zip(outcomes[c][mode],envelope))
                    compared += 1
    print('subset-cover pairs',sub,'menus',count,'all-size/allowance comparisons',compared)


@cache
def block(n):
    """Direct allocation of q requests between children with an XOR charge."""
    if n==1:
        return (0,0)
    a = split(n)
    out = [0]*(n+1)
    for i,x in enumerate(block(a)):
        for j,y in enumerate(block(n-a)):
            out[i+j] = max(out[i+j],x+y+int(bool(i)!=bool(j)))
    return tuple(out)


@cache
def price(n,m,t):
    """Separate slot-budget DP using only terminal block cost profiles."""
    if m==1:
        return max(x-t*i for i,x in enumerate(block(n)))
    a = split(n)
    return min(price(a,i,t)+price(n-a,m-i,t)
               for i in range(max(1,m-n+a),min(m,a+1)))


def oracle(n,m):
    return tuple(price(n,m,t) for t in range((n-1).bit_length()+1))


def checks():
    for n in range(1,33):
        for m in range(1,n+1):
            assert budgeted(n,m)==oracle(n,m)
    e = oracle(N,64)
    assert budgeted(N,64)==e==(191,80,25,0,0,0,0,0,0,0)
    assert all(min(t*k+x for t,x in enumerate(e))==cap for k,cap,_ in MENU)
    # Singleton <= 3 forces a 55-by-eight plus singleton starting cover.
    # Enumerate the three counts of subsequent splits directly.
    triples = 0
    best6 = bestall = N
    for x in range(56):
        for y in range(2*x+1):
            for z in range(2*y+1):
                triples += 1
                size = 56+x+y+z
                if x>=30 and y>=30 and z>=29:
                    bestall = min(bestall,size)
                if size>=best6:
                    continue
                if all(min(3*k,2*k+55-x,k+110-y,220-z)<=b for k,b,_ in MENU):
                    best6 = size
    assert best6==solve(N,MENU).slots==139
    assert bestall==universal(N,64).slots==145
    assert min(56+x+y+z for x in range(39,56) for y in range(30,2*x+1)
               for z in range(29,2*y+1))==154
    assert [solve(N,[(k,b+d,mode) for k,b,mode in MENU]).slots
            for d in (15,16)]==[69,62]
    assert [solve(N,[r]).slots for r in MENU]==[56,56,64,63,64,64]
    assert [universal(N,64,i).slots for i in (16,17)]==[66,62]
    print('528 small and one manifest terminal-cost profile, split triples',triples)
    num = 0
    for h in range(11):
        for m in range(1,(1<<h)+1):
            assert universal(1<<h,m).slots==perfect(h,m)[0]
            num += 1
    for h,m in [(16,256),(20,400),(32,1024),(64,4096),(96,9216),(128,16384)]:
        assert universal(1<<h,m).slots==perfect(h,m)[0]
        num += 1
    print('perfect formulas checked',num)


def replay():
    for filename,expected in exports().items():
        assert (ROOT/filename).read_text()==expected
    def root(vals):
        if len(vals)==1:
            return sha256(bytes([0])+vals[0]).digest()
        m = split(len(vals))
        return sha256(bytes([1])+root(vals[:m])+root(vals[m:])).digest()
    assert root(manifest()).hex()==json.loads((ROOT/'evidence/versions.json').read_text())['root']
    path = ROOT/'evidence/observations.csv'
    assert path.read_text()==observations()
    with path.open(newline='') as f:
        vals = list(csv.DictReader(f))
    assert (len(vals),sum(int(v['records']) for v in vals),
            sum(int(v['helper_bytes']) for v in vals))==(2205,487305,9663488)
    for key,c in layouts().items():
        # Independent max-convolution over retained blocks.
        out = [0]
        for w in c.widths():
            new = [0]*(len(out)+w)
            for i,x in enumerate(out):
                for j,y in enumerate(block(w)):
                    new[i+j] = max(new[i+j],x+y)
            out = new
        assert out[1:]==[int(v['helper_bytes'])//32 for v in vals if v['layout']==key]
    print('all five signed-run profiles matched a separate maximizer')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    tiny()
    checks()
    replay()
    for n,menu in [(0,[]),(1,[(0,0,'exact')]),(1,[(1,0,'other')]),(2,[(1,-1,'upto')])]:
        try:
            solve(n,menu)
        except ValueError:
            continue
        raise AssertionError('invalid menu accepted')
    print('Paper 27 checks passed')
