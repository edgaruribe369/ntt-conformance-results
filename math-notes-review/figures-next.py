"""Rebuild the drawings used by both papers with only the standard library."""
from pathlib import Path
import sys, math
root=Path(__file__).resolve().parent
d1=root/"03-balanced-readouts"
d2=root/"04-shared-noise"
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
        lines.append(r'\put(%d,141){\makebox(0,0)[l]{\textbf{%s}}}'%(120+i*95,name))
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
data=[[((s-1)/11, (s+v*math.log2(12//math.gcd(s,12)))/16) for s in range(1,13)] for v in [1,0]]
render(d1,range(1,13),[2**s for s in range(0,17,2)],'Active coordinates per row','Row count',['At minimum gain','Entropy bound'],data)

from decimal import Decimal as D, getcontext
getcontext().prec=65
p=D('0.000001')
a,b=D('.932'),D('2.5')
def series(i):
    seq=[]
    for m in range(1,33):
        val=((1-p)*a**m+p*b**m, ((1-p)*a+p*b)**m, D(1))[i]
        seq.append(((m-1)/31, (float(val.log10())+1)/8))
    return seq
render(d2,[1, '', '', '', '', '', '',8,'','','','', '', '', '',16,'','','','','','','',24,'','','','','','','',32],
       [r'$10^{%d}$'%j for j in range(-1,8)],'Number of blocks','Spectral norm',
       ['Shared','Independent','Cutoff'],[series(i) for i in range(3)])
