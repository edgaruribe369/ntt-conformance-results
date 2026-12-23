"""Rebuild the drawings used by both papers with only the standard library."""
from pathlib import Path
import sys, math
root=Path(__file__).resolve().parent
d1=root/"07-sequential-majority"
d2=root/"08-polarizer-stacks"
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
m=read(d1,'margins.csv')
points=[[(i/63,2*float(row[key])/s) for i,row in enumerate(m)]
        for key,s in [('expected_reads',127),('error',1)]]
labels=[v if v in (1,15,31,47,63,79,95,111,127) else '' for v in range(1,128,2)]
render(d1,labels,[0,10,20,30,40,50],'Absolute lead in the full list','Percent',
       ['Reads / 127','Disagreement'],points)

wine=read(d1,'wine.csv')
runs=[[r for r in wine if r['target']==v] for v in ('0','1/100')]
points=[[(i/5,float(row['mean_reads'])/100) for i,row in enumerate(batch)] for batch in runs]
render(d1,[1,7,15,31,47,63],[0,20,40,60,80,100],'Promised lead (categorical axis)',
       'Mean reads',['Zero error','1 percent'],points,'wine-figure.tex')

rows=read(d2,'grid.csv')
subsets=[[r for r in rows if float(r['angle_deg'])==90 and float(r['eta'])==.98 and
           float(r['delta_deg'])==d] for d in (0,5,10)]
points=[[(i/30,float(row['opt_robust_geo'])/.7) for i,row in enumerate(batch)]
        for batch in subsets]
render(d2,[i if i%4==0 or i==2 else '' for i in range(2,33)],
       [0,10,20,30,40,50,60,70],'Number of gaps, including the analyzer',
       'Power (percent)',[r'$0^\circ$',r'$5^\circ$',r'$10^\circ$'],points)
fits=read(d2,'sweep-fits.csv')
def harmonic(r,i):
    phase=math.radians(i*4)
    return float(r['a'])+float(r['b'])*math.cos(phase)+float(r['c'])*math.sin(phase)
points=[[(i/200,(harmonic(r,i)+.1)/1.1) for i in range(0,201,4)] for r in (fits[0],fits[2])]
render(d2,range(0,201,20),[-.1,0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1],
       'Rotation of middle polarizer (degrees)',r'Power ($\mu$W)',
       ['Ordinary fit','Zero floor'],points,'sweep-figure.tex')
