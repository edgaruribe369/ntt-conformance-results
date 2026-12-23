"""Rebuild the drawings used by both papers with only the standard library."""
from pathlib import Path
import sys, math
root=Path(__file__).resolve().parent
d1=root/"05-cyclic-records"
d2=root/"06-private-witnesses"
def render(out, ticks, verts, xlab, head, names, data):
    W,H=332,124
    lines=[r'\setlength{\unitlength}{1pt}\begin{picture}(404,178)(-38,-30)\footnotesize',
           r'\put(0,141){\makebox(0,0)[l]{\textit{'+head+'}}}']
    for i,label in enumerate(verts):
        y=H*i/(len(verts)-1)
        lines.extend([r'{\color[gray]{0.86}\put(0,%.1f){\line(1,0){%d}}}'%(y,W),
                      r'\put(-5,%.1f){\makebox(0,0)[r]{%s}}'%(y,label)])
    lines.append(r'\put(0,0){\line(1,0){332}}\put(0,0){\line(0,1){124}}')
    for j,label in enumerate(ticks):
        x=W*j/(len(ticks)-1)
        lines.append(r'\put(%.1f,-3){\line(0,1){3}}\put(%.1f,-11){\makebox(0,0){%s}}'%(x,x,label))
    lines.append(r'\put(166,-25){\makebox(0,0){%s}}'%xlab)
    for i,(name,series) in enumerate(zip(names,data)):
        color=['214C64','B54D30','107365'][i]
        lines.append(r'{\color[HTML]{%s}\linethickness{1.1pt}'%color)
        lines.append(r'\put(%d,141){\makebox(0,0)[l]{\textbf{%s}}}'%(107+i*93,name))
        for (x,y),(u,v) in zip(series,series[1:]):
            lines.append(r'\qbezier(%.2f,%.2f)(%.2f,%.2f)(%.2f,%.2f)'%(x*W,y*H,(x+u)*W/2,(y+v)*H/2,u*W,v*H))
        for x,y in series:
            lines.append(r'\put(%.2f,%.2f){\makebox(0,0){\rule[-1.2pt]{2.5pt}{2.5pt}}}'%(x*W,y*H))
        lines.append('}')
    lines.append(r'\end{picture}')
    doc='\n'.join(lines)+'\n'
    path=out/'figure.tex'
    if '--check' in sys.argv:
        assert path.read_text(encoding='utf-8') == doc, path
    else:
        path.write_text(doc,encoding='utf-8')
import csv
from fractions import Fraction as F
with (d1/'singleton.csv').open(encoding="ascii") as f:
    a=[r for r in csv.DictReader(f) if r['k']=='128' and 5<=int(r['m'])<=17]
assert len(a)==13
data=[[((int(r['m'])-5)/12,float(r[field])) for r in a] for field in
      ('singleton_union','ambiguity_upper','singleton_proxy')]
render(d1,range(5,18),[0,.2,.4,.6,.8,1],'Passes at width 128','Probability',
       ['Lower on $A$','Upper on $A$','Upper on $S$'],data)
sys.dont_write_bytecode=True
sys.path.insert(0,str(d2))
from collector import Collector
def points(n,weak=False):
    out=[]
    for i in range(41):
        c=F(5+i,20)
        model=Collector.paired(32,c/32,F(1,2) if weak else F(1),single=True)
        out.append((i/40,float(model.cdf(n))))
    return out
render(d2,[.25,.5,.75,1,1.25,1.5,1.75,2,2.25],[0,.2,.4,.6,.8,1],
       'Expected mismatches per pattern, $32q$','Full coverage',
       ['400 tests','687 tests','687, weak'],[points(400),points(687),points(687,True)])
