"""Regenerate all tables and vector plots from integer models and saved raw data."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
from math import comb
from pathlib import Path
from statistics import median
from delivery import read
from reserve import EXAMPLE, Reserve, paired_blocks

ROOT=Path(__file__).resolve().parent


def table(columns,rows):
    out=StringIO()
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(columns.split())
    writer.writerows(rows)
    return out.getvalue()


def label(x,y,alignment,title):
    return r'\put(%.3f,%.3f){\makebox(0,0)[%s]{%s}}'%(x,y,alignment,title)


def line(x,y,u,v,color='888888'):
    return (r'{\color[HTML]{%s}\qbezier(%.3f,%.3f)(%.3f,%.3f)(%.3f,%.3f)}'
            %(color,x,y,(x+u)/2,(y+v)/2,u,v))


def axes():
    return [r'\setlength{\unitlength}{1pt}\begin{picture}(410,175)(-25,-29)\footnotesize']


def finish(out):
    return '%\n'.join(out+[r'\end{picture}',''])


def frontier():
    m=Reserve([256]*8,EXAMPLE,1)
    out=axes()
    X=lambda rate: (rate-112)*3
    Y=lambda price: (price-208)*1.45
    for p in [224,240,256,272,288]:
        out.extend([line(0,Y(p),336,Y(p),'CCCCCC'),label(-4,Y(p),'r',str(p))])
    for r in range(112,225,16):
        out.append(label(X(r),-7,'c',str(r)))
    out+= [label(0,139,'l','Total credits'),label(165,-22,'c','Protected positions per date')]
    data=[]
    out.append(r'\linethickness{1.25pt}')
    for r in range(112,225):
        fast=m.fast(r)
        one=m.worst(r,1)
        data.append([r,fast.price,one.price,m.policy(r,0,()).price])
    for a,b in zip(data,data[1:]):
        if a[1]>a[2]:
            out.append(line(X(a[0]),Y(a[1]),X(b[0]),Y(b[1]),'AE4622'))
        out.append(line(X(a[0]),Y(a[2]),X(b[0]),Y(b[2]),'214C64'))
    out.extend([label(28,Y(278),'l',r'{\color[HTML]{AE4622}Current date only}'),
                label(39,Y(215),'c',r'{\color{ink}One date ahead}'),
                label(240,Y(233),'c','Same cost from 160 onward')])
    return table('rate same_day preview_1 no_loss_use',data),finish(out)


def timing():
    times,info=read(ROOT/'delivery.csv')
    prev=ROOT.parent/'13-key-retirement'/'local_trial.csv'
    if sha256(prev.read_bytes()).hexdigest()!='05539d6c49bf6724ca21a92addffc4577505f70e54b8f0398219c4c37c18784b':
        raise ValueError('earlier measurement snapshot changed')
    with open(prev) as source:
        singles=[int(r['migration_ns'])+int(r['reopened_restore_ns'])
                 for r in csv.DictReader(source) if int(r['batch'])==256]
    if len(singles)!=40:
        raise ValueError('earlier sample size')
    out=axes()
    X=lambda j: (j-1)*47
    Y=lambda ms: ms*5
    for k in (0,5,10,15,20,25):
        out.extend([line(0,Y(k),343,Y(k),'CCCCCC'),label(-5,Y(k),'r',str(k))])
    out.append(label(0,139,'l','Cumulative elapsed time (ms)'))
    out.append(label(167,-20,'c','Completed and verified lots'))
    out.append(label(331,23,'r',r'{\color[HTML]{AE4622}15 ms budget}'))
    out.append(line(0,75,343,75,'AE4622'))
    for j in range(8):
        out.append(label(X(j+1)+5,-7,'c',str(j+1)))
        for k,v in enumerate(times):
            out.append(r'{\color{ink}\put(%.3f,%.3f){\makebox(0,0){\rule{1.3pt}{1.3pt}}}}'%
                       (X(j+1)+0.3*k,Y(v[j]/1e6)))
    rows=[]
    for t in range(100,251):
        B=t*100000
        caps=[sum(u<=B for u in row) for row in times]
        rows.append([t/10,min(8,int(B//median(singles))),min(caps),median(caps),
                     max(caps),sum(p>=4 for p in caps),sum(p>=5 for p in caps)])
    return table('budget_ms isolated_projection low median high four five',rows),finish(out)


def experiments():
    grid,fig=frontier()
    empirical,measured=timing()
    yield 'frontier.csv',grid
    yield 'frontier.tex',fig
    yield 'budgets.csv',empirical
    yield 'timing.tex',measured
    rows=[]
    for d in range(2,9):
        m=paired_blocks(3,d,1)
        for p in range(1,d+1):
            for w in range(d+1):
                z=m.worst(p,w)
                if z.price!=d+2*max(0,d-p*(w+1)):
                    raise RuntimeError('unexpected family value')
                rows.append([d,p,w,z.price,*z.outages])
    yield 'paired.csv',table('length rate preview credits loss',rows)
    R=Reserve([256]*8,EXAMPLE,1)
    rows=[]
    for rate,w in [(112,0),(128,0),(160,0),(112,1)]:
        for history in R.scenarios():
            result=R.policy(rate,w,history)
            rows.append([rate,w,history[0] if history else 0,result.price,*result.uses])
    yield 'service.csv',table('rate preview loss total t1 t2 t3 t4 t5 t6 t7 t8',rows)
    rows=[]
    for campaigns,f in [(1,1),(1,2),(1,3),(1,4),(4,3),(8,5),(12,6)]:
        jobs=[(a+8*j,b+8*j,q) for a,b,q in EXAMPLE for j in range(campaigns)]
        n=8*campaigns
        m=Reserve([256]*n,jobs,f)
        floor=m.limit()[0]
        for p in sorted({floor, max(floor,256), 512}):
            z=m.fast(p)
            rows.append([n,f,sum(comb(n,k) for k in range(f+1)),floor,p,z.price,
                         ' '.join(map(str,z.outages)),len(z.chain)])
    yield 'scale.csv',table('T losses histories rate_floor rate total witness chain_size',rows)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--check',action='store_true')
    opt=cli.parse_args()
    for name,data in experiments():
        p=ROOT/name
        if opt.check:
            if p.read_bytes()!=data.encode():
                raise ValueError('mismatch in '+name)
        else:
            p.write_bytes(data.encode())
        print(name,len(data.splitlines())-int(name.endswith('csv')))
