"""Regenerate both vector plots directly from the mathematical models."""
from pathlib import Path
import sys, math
root = Path(__file__).resolve().parent
d1=root/'01-singleton-schedules'
d2=root/'02-entropy-symmetry'
sys.path[:0]=[str(d1),str(d2)]
import stress,uncertainty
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
        lines.append(r'\put(%d,141){\makebox(0,0)[l]{\textbf{%s}}}'%(113+i*86,name))
        for (x,y),(u,v) in zip(series,series[1:]):
            lines.append(r'\qbezier(%.2f,%.2f)(%.2f,%.2f)(%.2f,%.2f)'%(x*W,y*H,(x+u)*W/2,(y+v)*H/2,u*W,v*H))
        for x,y in series:
            lines.append(r'\put(%.2f,%.2f){\makebox(0,0){\rule[-1.2pt]{2.5pt}{2.5pt}}}'%(x*W,y*H))
        lines.append('}')
    lines.append(r'\end{picture}')
    doc = '\n'.join(lines)+'\n'
    path = out/'figure.tex'
    if '--check' in sys.argv:
        assert path.read_text(encoding='utf-8') == doc, path
    else:
        path.write_text(doc, encoding='utf-8')
base=stress.mid(4096,165,1.5)
counts=sorted(set(round(2**(k/4)) for k in range(49)))
data=[[(math.log2(k)/12,stress.report(k,ts,0)[1]/140) for k in counts] for ts in [base,base[::-1],stress.reorder(base)]]
render(d1,[1,4,16,64,256,1024,4096],range(0,141,20),'Active stations (logarithmic scale)','Mean slots','Descending Ascending Interleaved'.split(),data)
data=[[((a-3)/9,(math.log10(uncertainty.margins(10**-a)[j])+8)/14) for a in range(3,13)] for j in [2,4,5]]
render(d2,[r'$10^{-%s}$'%k for k in range(3,13)],[r'$10^{%s}$'%k for k in range(-8,7,2)],'Trace-distance cap per marginal','Error bound (bits)',['Note 220','Averaged','Conditional'],data)
