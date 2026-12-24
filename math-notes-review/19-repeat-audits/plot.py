"""Build the exact piecewise-linear risk figure as LaTeX drawing commands."""
from fractions import Fraction as Q
from pathlib import Path
import sys,json

ROOT=Path(__file__).resolve().parent


def plot():
    parts=json.loads((ROOT/'frontier.json').read_text())['upper']
    out=[r'\begingroup\scriptsize\setlength{\unitlength}{1pt}',
         r'\begin{picture}(366,188)']
    def put(x,y,txt):
        out.append(r'\put(%.3f,%.3f){%s}'%(float(x),float(y),txt))
    def line(x,y,a,b):
        out.append(r'\qbezier(%.4f,%.4f)(%.4f,%.4f)(%.4f,%.4f)'%
                   (x,y,(x+a)/2,(y+b)/2,a,b))
    for p in range(0,11):
        y=23+14*p
        put(25,y-2,r'\makebox(0,5)[r]{%d\%%}'%p)
        put(29,y,r'\color{black!14}\line(1,0){306}')
    for p in range(0,101,20):
        put(29+3.06*p,12,r'\makebox(0,6){%d\%%}'%p)
    put(182,0,r'\makebox(0,6){Upper bound on the probability that the failed set changes}')
    put(29,175,'Worst probability of two clean reports')
    y=23+1400*25/256
    put(29,y,r'\color{orange!80!black}\linethickness{0.9pt}\line(1,0){306}')
    put(33,y-10,r'\color{orange!75!black}Independent draws')
    put(29,93,r'\color{black!50}\line(1,0){306}')
    out.append(r'{\linethickness{1.35pt}\color{ink}')
    for row in parts:
        l,r=Q(row['left']),Q(row['right'])
        a,b=Q(row['stable']),Q(row['unrestricted'])
        def xy(x):
            return 29+306*x,23+1400*(a+x*(b-a))
        line(*xy(l),*xy(r))
    out.append('}')
    x=29+306*8/45
    put(x,23,r'\color{black!50}\line(0,1){70}')
    put(x,93,r'\color{ink}\makebox(0,0){\normalsize$\bullet$}')
    put(x+4,81,r'$8/45$')
    put(192,98,r'\color{ink}Optimal risk')
    out.extend([r'\end{picture}',r'\endgroup'])
    return '\n'.join(out)+'\n'


if __name__=='__main__':
    path=ROOT/'frontier.tex'
    data=plot()
    if sys.argv[1:]==['--build']:
        path.write_text(data)
    else:
        assert path.read_text()==data
