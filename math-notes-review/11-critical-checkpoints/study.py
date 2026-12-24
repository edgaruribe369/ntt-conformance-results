"""Rebuild all table data and both vector figures, completely offline."""
import argparse
import csv
from fractions import Fraction
from io import StringIO
import json
from math import ceil, sqrt
from pathlib import Path
from checkpoint import (layers, beta, fixed, phi, fixed_limit, lower_error,
                        upper_error, uncapped)

ROOT=Path(__file__).resolve().parent


def table(header,rows):
    s=StringIO()
    f=csv.writer(s,lineterminator='\n')
    f.writerow(header.split())
    for row in rows:
        f.writerow(format(x,'.10g') if isinstance(x,float) else x for x in row)
    return s.getvalue()


def enclosures():
    """Exact rational endpoints before outward conversion to integer millionths."""
    for L in (16,32,64,128):
        n=L**2
        V=[[A[j][n] for j in range(5)] for _,A,_ in layers(n,1,4,4*L+4)]
        for h in range(1,5):
            A=sum(2+Fraction(j,4)-Fraction(1,2*j+2) for j in range(1,h+1))
            assert abs(float(A)-upper_error(h,1))<1e-12
            for k in range(4,33):
                t=k*L//8
                a=k/8
                lo=(V[t+h][h]-A)/L
                hi=Fraction(V[t-1][h]+lower_error(h),L)
                assert lo<=hi
                try:
                    exact=phi(h,a)
                    assert float(lo)-1e-10<=exact<=float(hi)+1e-10
                    diff=V[t][h]-L*exact
                except NotImplementedError:
                    exact=diff=''
                yield (L,h,a,t,V[t][h],V[t+h][h],V[t-1][h],
                       int(lo*10**6//1),ceil(hi*10**6),exact,diff,fixed_limit(h,a))


def profiles():
    doc=json.loads((ROOT/'inputs.json').read_text())
    assert len(doc['runs'])==8 and len(doc['revision'])==40
    for name in ('8b','70b','405b','1t'):
        runs=[x for x in doc['runs'] if x['key']=='llama3-'+name]
        assert len(runs)==2 and len({x['metric']['checkpoint_size_GB'] for x in runs})==1
        assert all(len(x['sha'])==40 and x['key'] in x['path'] for x in runs)
        p={k:v for x in runs for k,v in x['metric'].items()}
        yield (name,p['save_checkpoint_duration_mean_seconds'],
               p['save_checkpoint_duration_stdev_seconds'],
               p['load_checkpoint_duration_mean_seconds'],p['checkpoint_size_GB'])


def case_study():
    n=10800
    cache={}
    for name,save,sd,load,size in profiles():
        for variant,c in [('mean',ceil(save)),('spread',ceil(save+2*sd)),('double',ceil(2*save))]:
            if c not in cache:
                costs=[[A[h][n] for h in range(4)] for b,A,_ in layers(n,c,3,100)]
                floors=[uncapped(n,c,h) for h in range(4)]
                cache[c]=costs,floors
            costs,floors=cache[c]
            r=ceil(load)+120
            for h in range(1,4):
                base=floors[h]+h*r
                W=[q[h]+h*r for q in costs]
                assert min(W)==base and W==sorted(W,reverse=True)
                for b,val in enumerate(W):
                    static,m=fixed(n,c,h,b,r)
                    assert val<=static
                    yield (name,variant,n,h,c,r,b,val,static,m,base,W.index(base),
                           W[b-1]-val if b else '',int(val<=1260),
                           int(val<=1380),b*size)


def contact():
    for h in (1,2):
        z=beta(h)
        nu=1+z*z/2
        for k in range(1,10):
            d=2**(-k)
            gap=phi(h,z-d)-z
            yield h,z,nu,d,gap,gap/d**nu


def limit_plot():
    return plot(0.5,3,2,5,[.5,1,1.5,2,2.5,3],[2,2.5,3,3.5,4,4.5,5],
                r'Scaled write budget $\alpha$',r'Reserve in units of $\sqrt{cn}$',
                [('Adaptive','214C64',[(x/100,phi(2,x/100)) for x in range(50,301)]),
                 ('Fixed','A54400',[(x/100,fixed_limit(2,x/100)) for x in range(50,301)])])


def case_plot(rows):
    main=[r for r in rows if r[0]=='405b' and r[1]=='mean' and r[3]==2 and 16<=r[6]<=75]
    return plot(16,75,1050,1930,[16,24,32,40,48,56,64,72],[1100,1260,1400,1600,1800],
                'Permitted write attempts','Reserve (seconds)',
                [('Adaptive','214C64',[(r[6],r[7]) for r in main]),
                 ('Fixed','A54400',[(r[6],r[8]) for r in main]),
                 ('Deadline','506C35',[(16,1260),(75,1260)])])


def plot(a,b,u,v,xt,yt,xlabel,ylabel,series):
    X=lambda x: 340*(x-a)/(b-a)
    Y=lambda y: 141*(y-u)/(v-u)
    body=[r'\setlength{\unitlength}{1pt}\begin{picture}(398,201)(-36,-30)\footnotesize']
    def label(x,y,s,anchor='c'):
        body.append(r'\put(%.3f,%.3f){\makebox(0,0)[%s]{%s}}'%(x,y,anchor,s))
    label(0,160,ylabel,'l')
    for y in yt:
        body.append(r'{\color[gray]{0.84}\put(0,%.3f){\line(1,0){340}}}'%Y(y))
        label(-5,Y(y),y,'r')
    for x in xt:
        label(X(x),-10,x)
    label(170,-24,xlabel)
    for j,(name,color,points) in enumerate(series):
        body.append(r'{\color[HTML]{%s}\linethickness{1.05pt}'%color)
        label(193+j*61,160,r'\textbf{%s}'%name)
        for (x,y),(s,t) in zip(points,points[1:]):
            assert u<=y<=v and u<=t<=v
            body.append(r'\qbezier(%.3f,%.3f)(%.3f,%.3f)(%.3f,%.3f)'%(
                X(x),Y(y),X((x+s)/2),Y((y+t)/2),X(s),Y(t)))
        body.append('}')
    return '\n'.join(body+[r'\end{picture}',''])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run without optimization')
    rows=list(case_study())
    outputs={
        'scenarios.csv':table('profile scale n h c r b adaptive fixed fixed_saves uncapped first_optimal gain feasible_1260 feasible_1380 size_times_b',rows),
        'enclosures.csv':table('L h alpha b V V_plus_h V_minus_one lower_millionths upper_millionths analytic residual fixed',enclosures()),
        'contact.csv':table('h beta exponent distance gap ratio',contact()),
        'profiles.csv':table('profile save_mean save_sd load_mean size_GB_field',profiles()),
        'limit.tex':limit_plot(),'scenario.tex':case_plot(rows)}
    for name,body in outputs.items():
        path=ROOT/name
        if args.check:
            if path.read_bytes()!=body.encode():
                raise ValueError('Output differs: '+name)
        else:
            path.write_bytes(body.encode())
        print(name,len(body.splitlines())-int(name.endswith('.csv')))


if __name__=='__main__':
    main()
