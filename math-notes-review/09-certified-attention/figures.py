"""Rebuild the drawings used by paper 9 with only the standard library."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
d1=root

def render(out, ticks, verts, xlab, head, names, data, namefile='figure.tex'):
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
    path=out/namefile
    if '--check' in sys.argv:
        assert path.read_text(encoding='utf-8') == doc, path
    else:
        path.write_text(doc,encoding='utf-8')
import csv
def read(folder,table):
    with (folder/table).open(encoding='ascii') as stream:
        return list(csv.DictReader(stream))
def points(rows,field,vmin,vmax):
    return [(i/(len(rows)-1),(float(r[field])-vmin)/(vmax-vmin)) for i,r in enumerate(rows)]

m=read(d1,'batch.csv')
def batch(t):
    a=[r for r in m if int(r['capacity'])==16 and int(r['tau'])==t and r['rule']=='fixed' and int(r['batch']) in [1,2,4,8,16,32,64]]
    return points(a,'savings_pct',-30,60)
render(d1,[1,2,4,8,16,32,64],[-30,-15,0,15,30,45,60],
       'Queries sharing a single fetch (log scale)',r'Saving (\%)',
       [r'$\tau=64$',r'$\tau=1024$',r'$\tau=4096$'],
       [batch(t) for t in [64,1024,4096]],'batch-plot.tex')

m=read(d1,'digits-summary.csv')
def capacity(rule,field):
    a=[r for r in m if r['tau']=='4096' and r['rule']==rule and r['layout']=='label']
    return points(a,field,-20,100)
render(d1,[4,8,16,32,64],[-20,0,20,40,60,80,100],
       'Maximum keys per page (log scale)',r'Saving (\%)',
       ['Payload','With index','Box, all'],
       [capacity('fixed','payload_saved_pct'),capacity('fixed','cold_saved_pct'),
        capacity('box','cold_saved_pct')],'traffic-plot.tex')

m=read(d1,'scalar.csv')
from statistics import median
def shrink(name):
    return [(i/6,median(float(r['fraction_removed']) for r in m if r['shape']==name and int(r['eighths'])==i+1)) for i in range(7)]
render(d1,['1/8','2/8','3/8','4/8','5/8','6/8','7/8'],[0,20,40,60,80,100],
       'Distance sum as a fraction of capacity',r'Removed (\%)',
       ['Constant','Mixed','Ordered'],
       [shrink(x) for x in ['constant','mixed','ordered']],'scalar-plot.tex')
