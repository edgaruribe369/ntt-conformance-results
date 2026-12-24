"""Render the confirmation figure in native LaTeX from archived decision times."""
from pathlib import Path
import csv
from collections import Counter
from statistics import median
import sys

ROOT=Path(__file__).resolve().parent


def make():
    with (ROOT/'confirm'/'events-31109.csv').open() as src:
        rows=list(csv.DictReader(src))
    methods=['full','flow','fused','lift']
    times={m:{} for m in methods}
    scene={}
    for row in rows:
        n=int(row['cohort'])
        scene[n]=row['scene']
        for m in methods:
            if row[m]!='pending':
                times[m].setdefault(n,int(row['elapsed_ns']))
    assert len(scene)==240
    lag={n:t-times['lift'][n] for n,t in times['fused'].items()}
    assert min(lag.values())>=0
    fast=[t for t in lag.values() if t>0]
    print('Earlier by scene',Counter(scene[k] for k,v in lag.items() if v))
    print('Earlier, median ns among earlier, sum ns',len(fast),median(fast),sum(fast))
    colors=['gray','orange!80!black','teal!80!black','blue!70!black']
    labels=['Full','Flow','Mixed','Exact']
    out=[r'\begingroup\setlength{\unitlength}{1pt}\scriptsize',
         r'\begin{picture}(378,169)']
    for n in range(0,241,60):
        y=21+n*.55
        out.append(fr'\put(21,{y:.2f})'+'{'+r'\color{black!15}\line(1,0){280}}')
        out.append(fr'\put(17,{y-3:.2f})'+'{'+r'\makebox(0,6)[r]{'+str(n)+'}}')
    for t in range(0,17,2):
        x=21+t*17.5
        out.append(fr'\put({x:.1f},11)'+'{'+r'\makebox(0,6){'+str(t)+'}}')
    out.extend([r'\put(161,0){\makebox(0,6){Elapsed time (ms)}}',
                r'\put(21,159){Cohorts decided by the indicated time}'])
    for method,color,label,offset in zip(methods,colors,labels,[0,0,-5,5]):
        vals=[sum(ns<=t*1000000 for ns in times[method].values()) for t in range(17)]
        print(method,vals)
        out.append(r'{\color{'+color+r'}\linethickness{1.25pt}')
        for t,n in enumerate(vals[1:],1):
            x=21+(t-1)*17.5
            y=21+vals[t-1]*.55
            out.append(fr'\put({x:.1f},{y:.2f})'+'{'+r'\line(1,0){17.5}}')
            if n>vals[t-1]:
                out.append(fr'\put({x+17.5:.1f},{y:.2f})'+'{'+r'\line(0,1){'+f'{(n-vals[t-1])*.55:.2f}'+'}}')
        out.append(fr'\put(305,{21+vals[-1]*.55-2+offset:.2f})'+'{'+label+' '+str(vals[-1])+'}}')
    out.extend([r'\end{picture}',r'\endgroup'])
    return '\n'.join(out)+'\n'


if __name__=='__main__':
    output=make()
    file=ROOT/'times.tex'
    if sys.argv[1:]==['--build']:
        file.write_text(output)
    elif output!=file.read_text():
        raise ValueError('Figure differs from the frozen trace.')
