"""Check every four-loss decision against a direct scan of the admissible tables."""
import csv
from collections import Counter
from io import StringIO
from pathlib import Path
import sys
from batches import table
from reports import encode, recover, decide, interval, primitive
from lab.verify import FLOOR_MISSES

ROOT=Path(__file__).resolve().parent


def profile():
    x=tuple(t for row in FLOOR_MISSES for t in row)
    sample=encode(FLOOR_MISSES,64)
    tallies=Counter()
    for holes in table():
        u=primitive(holes)
        y=dict(sample,readings=[None if i in holes else v for i,v in enumerate(sample['readings'])])
        for ordered in (False,True):
            lo,hi=interval(x,u,64,ordered)
            if lo==hi:
                continue
            result=recover(y,ordered=ordered)
            assert result['status']=='ambiguous'
            maxima=[max(a+t*b for a,b in zip(x,u)) for t in range(lo,hi+1)]
            low,high=min(maxima),max(maxima)
            assert low<=26<=high
            for cap in range(65):
                verdict=decide(result,cap)
                assert verdict==('pass' if high<=cap else 'fail' if low>cap else 'unresolved')
                tallies[ordered,cap,verdict]+=1
    data=StringIO()
    writer=csv.writer(data,lineterminator='\n')
    writer.writerow(('ordered','max_per_route','matrix_ambiguous','forced_pass','forced_fail','unresolved'))
    for ordered,k in [(False,937),(True,355)]:
        for cap in range(65):
            counts=[tallies[ordered,cap,v] for v in ('pass','fail','unresolved')]
            assert sum(counts)==k
            writer.writerow((int(ordered),cap,k,*counts))
            if cap in (16,20,23,24,25,26,27,28,32,40,60,64):
                print(ordered,cap,k,*counts)
    return data.getvalue()


def figure():
    counts=tuple(table().values())
    points=[(B,*[sum(c[k]>B for c in counts) for k in (0,1)])
            for B in (1,4,16,32,64,128,256,512,1024)]
    lines=[r'\begingroup\scriptsize\setlength{\unitlength}{1pt}',
           r'\begin{picture}(390,181)']
    def put(x,y,s):
        lines.append(r'\put(%.2f,%.2f){%s}'%(x,y,s))
    put(2,166,'Cell cap')
    put(48,166,r'All tables')
    put(228,166,r'Ordered rows')
    for i,(B,n,m) in enumerate(points):
        y=146-16*i
        put(33,y,r'\makebox(0,8)[r]{%s}'%B)
        for x,k,color in ((48,n,'ink'),(228,m,'teal!75!black')):
            put(x,y,r'\color{black!8}\rule{115pt}{7pt}')
            put(x,y,r'\color{%s}\rule{%.3fpt}{7pt}'%(color,115*k/len(counts)))
            put(x+121,y,r'\makebox(0,7)[l]{%s}'%format(k,','))
    lines.extend([r'\end{picture}',r'\endgroup'])
    return '\n'.join(lines)+'\n'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    for name,contents in [('decisions.csv',profile()),('guarantees.tex',figure())]:
        path=ROOT/name
        if sys.argv[1:]==['--build']:
            path.write_text(contents)
        else:
            assert path.read_text()==contents
