"""Shared batch traffic moments. No sampling is used."""
import argparse, csv, io, math, unittest
from pathlib import Path
from fractions import Fraction as F
from digits import (source, group, summarize_page, describe, exact, distance,
                    width, N, Q, RECORD, BOX, EXTRA, TAUS, page_sizes)
from routing import Plan
from certify import bounds, Weights, winner

D = Path(__file__).resolve().parent
BATCHES = (1,2,3,4,5,6,8,12,16,24,32,64,128,297)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def rebuild(src,cap):
    x,y=source(src)
    pages=[summarize_page(g,x,y) for g in group('label',cap,x,y)]
    wts={t:Weights(t) for t in TAUS}
    out=[]
    for i,q in enumerate(x[N:]):
        desc=[describe(q,sum(z*z for z in q),p) for p in pages]
        ds=[distance(q,z) for z in x[:N]]
        masks=[]
        for t,w in wts.items():
            full=winner(*exact(range(N),y,ds,w))
            assert full is not None
            bx=[bounds(w,c,l,u) for _,c,l,u,_ in desc]
            sm=[bounds(w,c,l,u,s) for _,c,l,u,s in desc]
            order=sorted(range(len(bx)), key=lambda j:-width(bx[j]))
            masks=[]
            for initial in (bx,sm):
                live=list(initial)
                mask=0
                for j in order+[None]:
                    lo,hi=[list(map(sum,zip(*col))) for col in zip(*live)]
                    hit=winner(lo,hi)
                    if hit is not None:
                        assert hit==full
                        break
                    assert j is not None
                    live[j]=exact(desc[j][0],y,ds,w)
                    mask |= 1<<j
                masks.append(format(mask,'025x'))
            pub,opened=[],[]
            for (ids,hist,_,_,_),(lo,hi) in zip(desc,sm):
                c=hist.index(len(ids))
                el,eh=exact(ids,y,ds,w)
                pub.append((c,lo[c],hi[c],len(ids)))
                opened.append((el[c],eh[c]))
            plan=Plan(pub,10)
            for mode in ('global','pair','credit'):
                label,chosen,_,_=plan.run(mode,opened.__getitem__)
                assert label==full
                masks.append(format(sum(1<<j for j in chosen),'025x'))
            out.append([i,t,cap,*masks])
    return out


def masks(data,t,rule,sizes,cap):
    logname='digits-label.csv' if rule in ('box','fixed') else 'routing-trace.csv'
    log={int(r['query']):r for r in rows(D/logname)
         if int(r['capacity'])==cap and int(r['tau'])==t}
    result=[0]*len(sizes)
    qs=[r for r in data if int(r['tau'])==t and int(r['capacity'])==cap]
    assert [int(r['query']) for r in qs]==list(range(Q))
    for i,r in enumerate(qs):
        v=int(r[rule],16)
        assert v>>len(sizes)==0 and int(r['fixed'],16)&~int(r['box'],16)==0
        assert v.bit_count()==int(log[i][rule+'_pages'])
        assert sum(z for j,z in enumerate(sizes) if v>>j&1)==int(log[i][rule+'_keys'])
        for j in range(len(sizes)):
            if v>>j&1:
                result[j]|=1<<i
    return result


def moments(n,requested,byte_weights,b):
    """First two raw moments via inclusion-exclusion."""
    if not 1<=b<=n or len(requested)!=len(byte_weights):
        raise ValueError('incompatible dimensions or batch')
    den=math.comb(n,b)
    miss=[math.comb(n-k,b) for k in range(n+1)]
    a=z=0
    for j,(s,w) in enumerate(zip(requested,byte_weights)):
        no=miss[s.bit_count()]
        a+=w*(den-no)
        z+=w*w*(den-no)
        for i in range(j):
            u=requested[i]
            both=den-no-miss[u.bit_count()]+miss[(s|u).bit_count()]
            z+=2*w*byte_weights[i]*both
    mu=F(a,den)
    return mu,F(z,den)-mu*mu


def summary(data,cap):
    sz=page_sizes('label',cap)
    weights=[RECORD*z for z in sz]
    full=sum(weights)
    for t in TAUS:
        for rule in ('box','fixed','global','pair','credit'):
            per=BOX if rule=='box' else BOX+EXTRA
            req=masks(data,t,rule,sz,cap)
            meta=len(sz)*per
            eb=0
            first=None
            for b in range(1,Q+1):
                mean=sum(w*(math.comb(Q,b)-math.comb(Q-v.bit_count(),b))
                         for v,w in zip(req,weights))
                if mean >= (full-meta)*math.comb(Q,b):
                    first=b
                    break
            for b in sorted(set(BATCHES)|({first} if first else set())):
                mu,var=moments(Q,req,weights,b)
                assert mu>=eb and var>=0
                eb=mu
                yield [cap,t,rule,b,meta,first or 'none',format(float(mu),'.9f'),
                       format(math.sqrt(float(var)),'.9f'),
                       format(100*float(1-(mu+meta)/full),'.8f'),str(mu),str(var)]

def emit(fields,body):
    f=io.StringIO()
    wr=csv.writer(f,lineterminator='\n')
    wr.writerow(fields.split())
    wr.writerows(body)
    return f.getvalue()


class Checks(unittest.TestCase):
    def test_direct(self):
        req=[1,7,14,0,9,15]
        weights=[20,12,9,1,3,6]
        for b in range(1,5):
            z=[sum(w for r,w in zip(req,weights) if r&s)
               for s in range(16) if s.bit_count()==b]
            mu=F(sum(z),len(z))
            self.assertEqual(moments(4,req,weights,b),
                             (mu,sum((x-mu)**2 for x in z)/len(z)))
    def test_dependent(self):
        self.assertEqual(moments(2,[1,2],[17,17],1),(17,0))
        self.assertEqual(moments(2,[1,1],[17,17],1),(17,289))
    def test_invalid(self):
        with self.assertRaises(ValueError):
            moments(3,[0],[1],0)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path)
    p.add_argument('--check',action='store_true')
    a=p.parse_args()
    if not unittest.main(argv=['batch.py'],exit=False).result.wasSuccessful():
        raise SystemExit(1)
    f=D/'masks.csv'
    if a.source:
        s=emit('query tau capacity box fixed global pair credit',rebuild(a.source,16)+rebuild(a.source,32))
        if a.check:
            assert f.read_text()==s
        else:
            f.write_text(s)
    out=emit('capacity tau rule batch metadata first_loss mean_payload sd_payload savings_pct mean_exact variance_exact',[r for cap in (16,32) for r in summary(rows(f),cap)])
    f=D/'batch.csv'
    if a.check:
        assert f.read_text()==out
    else:
        f.write_text(out)
    print('checked page masks and batch moments')
