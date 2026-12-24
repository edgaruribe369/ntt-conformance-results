"""Exact miss curves and independent replay of the saved archive experiments."""
from collections import defaultdict
from fractions import Fraction as Q
from io import StringIO
from itertools import chain
import csv
import sys
from paired import risk,miss,compact,certify
from frontier import ROWS,COLS,M
from design import plans,adjudicate,SMALL,LARGE
from lab import FIELDS,ROOT,RUNS,cases,sample,situations


def costs(name,x):
    a,b,h=zip(*x)
    n=8 if name in LARGE else 4
    p=plans(name)
    def marginal(v):
        return sum(w*miss(n,t,tuple(v)) for t,w in p.items())
    if name in ('fresh','fresh80'):
        return marginal(a)*marginal(b)
    if name=='reuse':
        return marginal(tuple(i+j-k for i,j,k in x))
    return sum(w*risk(n,s,x) for s,w in p.items())


def table():
    out=StringIO()
    wr=csv.writer(out,lineterminator='\n')
    wr.writerow(['history','changes',*SMALL])
    for x in COLS:
        wr.writerow([compact(x),3-sum(h for _,_,h in x),*(costs(k,x) for k in SMALL)])
    for c in range(4):
        allowed=[x for x in COLS if 3-sum(h for _,_,h in x)<=c]
        val,p,d=certify(ROWS,allowed,4)
        comp={k:max(costs(k,x) for x in allowed) for k in SMALL}
        assert comp[('fixed','persist2','persist1','fresh')[c]]==val
        assert all(v>=val for v in comp.values())
        print('At most',c,'replacements:',[(k,str(v)) for k,v in comp.items()])
        print('Dual certificate',[(compact(x),str(w)) for x,w in d.items()])
    print('Disjoint-only minimum',certify([s for s in ROWS if sum(h for _,_,h in s)==0],COLS,4)[0])
    for name in ('fixed','persist2','persist1','robust','disjoint'):
        print(name,[(compact(k),str(w)) for k,w in plans(name).items()])
    t=Q(8,45)
    dual={1:Q(17,185),12:Q(96,185),33:Q(72,185)}
    assert min(sum((1-t)*row[i]*w for i,w in dual.items())+t*row[6] for row in M)==Q(1,20)
    assert max(costs('robust',x) for x in COLS if sum(h for _,_,h in x)==3)==Q(1,28)
    assert max(costs('robust',x) for x in COLS)==Q(13,112)
    return out.getvalue()


def read(folder):
    for filename in ('small.csv','large.csv'):
        with (folder/filename).open() as src:
            reader=csv.DictReader(src)
            assert reader.fieldnames==FIELDS
            for row in reader:
                yield [row[k] if k=='method' else int(row[k]) for k in FIELDS]


def replay(folder):
    logs=read(folder)
    groups=defaultdict(list)
    for h,x,n,name,t in cases():
        number,method,trial,opens,checks,u,v,ns=next(logs)
        assert (number,method,trial)==(h,name,t)
        days=sample(h,name,t)
        assert checks==sum(map(len,days)) and ns>0
        assert opens==sum(len(set(i//n for i in day)) for day in days)
        evidence=[]
        counts=[]
        for d,day in enumerate(days):
            stale=0
            for slot in day:
                i,j=divmod(slot,n)
                a,b,c=x[i]
                old=(j<a) if not d else (j<c or a<=j<a+b-c)
                stale+=old
                evidence.append((d,slot,'stale' if old else 'current'))
            counts.append(stale)
        assert counts==[u,v]
        assert adjudicate(days,evidence)==('detected' if u+v else 'clean')
        groups[name].append((h,checks,u+v,ns))
    assert next(logs,None) is None
    print('method, campaigns, individual reads, stale reads, both clean, expected clean, p50 ns, p95 ns')
    X=situations()
    for method,events in groups.items():
        durations=sorted(z for _,_,_,z in events)
        expected=RUNS*sum(costs(method,X[h]) for h in set(row[0] for row in events))
        h,c,y,t=zip(*events)
        print(method,len(events),sum(c),sum(y),y.count(0),round(float(expected),3),
              *(durations[(len(t)*p+99)//100-1] for p in (50,95)))
    all_rows=list(chain.from_iterable(groups.values()))
    h,c,y,t=zip(*all_rows)
    print('all',len(c),sum(c),sum(y),y.count(0),sum(c)*4096)
    for name in ('fresh','fixed','robust'):
        subset=[r for r in groups[name] if r[0]==6]
        print('history 6',name,'miss count',sum(v==0 for _,_,v,_ in subset),
              'expected rate',costs(name,X[6]))
    assert len(all_rows)==20032


def omissions():
    days=sample(0,'robust',0)
    e=[(d,i,'current') for d,day in enumerate(days) for i in day]
    assert adjudicate(days,e)==adjudicate(days,e+[e[0]])=='clean'
    assert adjudicate(days,e[:-1])=='pending'
    stale=(*e[-1][:2],'stale')
    assert adjudicate(days,e[:-1]+[stale])=='detected'
    assert adjudicate(days,e+[stale])=='inconsistent'
    assert adjudicate(days,e+[(1,100,'current')])=='inconsistent'
    assert adjudicate(days,e+[(1,0,'unknown')])=='inconsistent'
    assert adjudicate(days,[])=='pending'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    out=table()
    if sys.argv[1:]==['--build']:
        (ROOT/'curves.csv').write_text(out)
    else:
        assert (ROOT/'curves.csv').read_text()==out
    omissions()
    replay(ROOT/(sys.argv[1] if len(sys.argv)>1 and sys.argv[1]!='--build' else 'observations'))
