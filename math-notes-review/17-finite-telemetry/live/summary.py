"""Reproduce time, quota, byte and combinatorial tables offline."""
from collections import Counter
from csv import DictReader
from math import comb
from statistics import median
from sys import argv
from protocol import (ROOT, CASES, ROUNDS, D, L, R, COLS, ACKCOLS, CODECS,
                      HEADER, BLOCKS, SLOTS, read, replay, quantile, analyze, report)


def counts_by_total():
    def convolve(low,high):
        a=Counter({0:1})
        for _ in range(D):
            b=Counter()
            for n,k in a.items():
                for j in range(low,high+1):
                    b[n+j]+=k
            a=b
        return a
    full,good=convolve(0,L),convolve(R,L)
    assert sum(full.values())==(L+1)**D
    assert [n for n in range(SLOTS+1) if 0<good[n]<full[n]]==list(range(760,795))
    for n in (760,780,794,795):
        assert full[n]==comb(SLOTS-n+D-1,D-1)
        print(n,'full, passing, index bits',full[n],good[n],(full[n]-1).bit_length())
    s=L-R+1
    for N in ((L+1)**D,s**(D-1),(SLOTS+1)*s**(D-1),(D*R+s)*s**(D-1)):
        print('states, bits',N,(N-1).bit_length())


def malformed():
    ok=[report(0,'clear',b,h,(0,)*D) for b in range(BLOCKS) for h in range(3)]
    for bad,T in [(ok[:-1],0),(ok[1:]+ok[:1],0),([ok[0]]+ok[:-1],0),
                  ([ok[0][:-1]]+ok[1:],0),(ok,SLOTS+1),(ok,-1),
                  ([report(1,'clear',0,0,(0,)*D)]+ok[1:],0)]:
        try:
            replay(bad,T,0,'clear')
        except ValueError:
            continue
        raise AssertionError('unexpected acceptance')
    print('Seven manifest/length/range rejections verified.')


def service(root):
    assert analyze(root).encode()==(root/'cohorts.csv').read_bytes()
    e=read('restores.csv',COLS,root)
    a=read('journal.csv',ACKCOLS,root)
    print('Records, bytes, current:',len(e),sum(x['size'] for x in e),sum(x['current'] for x in e))
    times=[('all',e)]+[(str(n)+'KiB',[v for v in e if v['size']==1024*n]) for n in (1,4,16,64)]
    for label,data in times+[('append',a)]:
        for k in data[0]:
            if k.endswith('_ns'):
                print(label,len(data),k,'p50/p95/p99/max',
                      *(quantile([x[k] for x in data],p) for p in (50,95,99,100)))
    print('Data frame bytes, all data frames',4+HEADER.size+sum(c.nbytes for c in CODECS),
          sum(len(report(x['trial'],x['case'],x['block'],x['phase'],(0,)*D))+4 for x in a))
    errors=Counter()
    for t in range(ROUNDS):
        for case in CASES:
            rows=[x for x in e if (x['trial'],x['case'])==(t,case) and x['current']]
            groups=[sorted(x['end_ns'] for x in rows if x['slot']//L==i) for i in range(D)]
            ok=all(len(g)>=R for g in groups)
            deadline=max(g[R-1] for g in groups) if ok else None
            timed=[sum(z<=200000 for z in g) for g in groups]
            if ok:
                assert all(sum(z<=deadline for z in g)>=R for g in groups)
                assert any(sum(z<deadline for z in g)<R for g in groups)
                print(t,case,'required ns, hits and minimum at 200 us',deadline,sum(timed),min(timed))
            errors['job only']+=int(not ok)
            errors['aggregate only']+=int(not ok and len(rows)>=D*R)
            errors['aggregate only at 200 us']+=int(min(timed)<R and sum(timed)>=D*R)
    assert errors['job only']==9 and errors['aggregate only']==6
    print('False passes on designed cases:',dict(errors))


def cpu():
    with (ROOT/'bench'/'timing.csv').open() as src:
        rows=list(DictReader(src))
    for d in ('8','16'):
        def measurements(name):
            data=[r for r in rows if r['d']==d and r['method']==name]
            return (int(data[0]['payload_bytes']),median(int(r['cpu_ns'])/96000 for r in data))
        b,c=measurements('carry')
        print(d,'ranked/carry',measurements('ranked')[1]/c)
        for name in ('packed','words16'):
            size,cost=measurements(name)
            print(d,'vs',name,'CPU increase %, implicit Mbit/s',100*(c/cost-1),80*(size-b)/(c-cost))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    counts_by_total()
    malformed()
    service(ROOT/argv[1] if len(argv)>1 else ROOT/'trace')
    cpu()
