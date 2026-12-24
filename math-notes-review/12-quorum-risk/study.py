"""Rebuild or check the tables and graphics, with no network or external packages."""
import csv
from io import StringIO
from pathlib import Path
import sys
from math import comb, log10
from fractions import Fraction as Q
from risk import payoff, summary, bounds, costs, optimize, dot, envelope, split_loss, erased


ROOT = Path(__file__).resolve().parent
SIZES = (3,5,7)
W = tuple(payoff(24, r) for r in SIZES)


def write(name, columns, rows):
    text = StringIO()
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(columns.split())
    writer.writerows(rows)
    path = ROOT/name
    if "--check" in sys.argv:
        if path.read_text() != text.getvalue():
            raise ValueError(name + " differs from regenerated data")
    else:
        path.write_text(text.getvalue())


def show(layout):
    return "|".join(f"{a}-{b}:{d}" for a,b,d in layout)


def sparse(p):
    return "|".join(f"{i}:{x}" for i,x in enumerate(p) if x)


def nodes_text(xs):
    return "|".join(map(str,xs))


def charts_and_sizes():
    rows, profiles, extrema, points = [], [], [], [[],[],[]]
    for n in (12,24,36):
        workload = tuple(payoff(n,r) for r in SIZES)
        rare, free = costs(workload)
        for b in range(2,min(25,n+1)+1):
            for label, rr, allowed in [("rare",True,(1,2)),("free",False,(1,2)),
                                        ("linear",True,(1,))]:
                _, L = optimize(workload,b,rr,allowed)
                score, i, nodes = max(rare[key] for key in L)
                gap = max(free[key][0] for key in L)
                rows.append((n,b,label,score,gap, SIZES[i] if score else "",
                             nodes_text(nodes) if score else "",show(L)))
                if n == 24 and b <= 20:
                    y = (log10(float(score))+5)/4
                    points[["rare","free","linear"].index(label)].append(((b-2)/18,y))
    write("design.csv","sites budget method rare_slope free_gap worst_r_rare nodes layout",rows)
    render(ROOT,range(2,21,2),[r"$10^{%d}$"%j for j in range(-5,0)],
           "Counter budget", "Width / mean", ["Rare design","Free design","Linear bins"],
           points, "costs.tex")
    damaged = envelope(W[-1], ((0,24,1),))
    retained = envelope(W[-1], optimize(W,8)[1])
    loss = []
    for eta in map(Q,("0","1/1000000","1/10000","1/1000","1/100","1/10")):
        width,z = split_loss(retained,damaged,eta,Q(6,25))
        loss.append((eta,width,z))
    write("erasures.csv","missing_fraction width missing_mean_contribution",loss)
    curves = []
    for b in (3,4,6):
        _, L = optimize(W,b)
        h = envelope(W[-1], L)
        curves.append([(float(x)/24,float(g)/.35) for x,g,_ in h])
        profiles.extend((b, x,g,nodes_text(nodes)) for x,g,nodes in h)
    write("profiles.csv","budget mean gap nodes",profiles)
    render(ROOT, range(0,25,3),[5*i for i in range(8)],"Common fleet mean",
           "Width (\\%)", ["3 counters","4 counters","6 counters"],curves,"hulls.tex")
    for r,f in zip(SIZES,W):
        obs = ((Q(1),Q(24,100),Q(276,10000)),)
        (lo,p),(hi,q) = bounds(f,((0,24,2),),obs)
        iid = Q(sum(comb(r,j)*99**(r-j) for j in range(r//2+1,r+1)),100**r)
        extrema.append((r,lo,iid,hi,sparse(p),sparse(q)))
    write("independence.csv","r lower iid upper lower_law upper_law",extrema)


def study():
    with (ROOT/"footprint.csv").open() as f:
        rows = [tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    measured, endpoints = [], []
    for year in (2023,2024):
        sample = [t[1:] for t in rows if t[0] == year]
        total = sum(t[-1] for t in sample)
        p = [Q(0)]*25
        blank = mixed = unknown = Q(0)
        for a,e,u,missing,c in sample:
            weight = Q(c,total)
            p[a+e+u] += weight
            blank += missing*weight
            unknown += missing*weight*(1-W[0][a+e+u])
            mixed += weight*(Q(a*e+e*u+a*u,64)-Q(2*a*e*u,512))
        measured.append((year,total,blank*total,dot(range(25),p),dot(W[0],p),mixed,
                         dot(W[0],p)+unknown,sparse(p)))
        for i,f in enumerate((*W,tuple(y-x for x,y in zip(W[0],W[-1])))):
            exact = dot(f,p)
            for b in (2,3,4,5,6,8,10,12,16,20,25):
                for label, rr in (("rare",True),("free",False)):
                    _,L = optimize(W,b,rr)
                    obs = summary(L,p)
                    (lo,pl),(hi,ph) = bounds(f,L,obs)
                    if not lo <= exact <= hi or summary(L,pl)!=obs or summary(L,ph)!=obs:
                        raise ValueError("invalid empirical bounds")
                    endpoints.append((year,[3,5,7,"7minus3"][i],b,label,lo,exact,hi,
                                      sparse(pl),sparse(ph)))
    write("counts.csv","year groups any_blank mean uniform3 spread3 blanks_max3 law",measured)
    write("empirical.csv","year r budget method lower exact upper lower_law upper_law",
          endpoints)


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
        lines.append(r'\put(%d,141){\makebox(0,0)[l]{\textbf{%s}}}'%(81+i*113,name))
        for (x,y),(u,v) in zip(series,series[1:]):
            lines.append(r'\qbezier(%.2f,%.2f)(%.2f,%.2f)(%.2f,%.2f)'%(x*W,y*H,(x+u)*W/2,(y+v)*H/2,u*W,v*H))
        for x,y in series:
            lines.append(r'\put(%.2f,%.2f){\makebox(0,0){\rule[-1.2pt]{2.5pt}{2.5pt}}}'%(x*W,y*H))
        lines.append('}')
    lines.append(r'\end{picture}')
    doc='\n'.join(lines)+'\n'
    path=out/namefile
    if '--check' in sys.argv:
        if path.read_text(encoding='utf-8') != doc: raise ValueError(path)
    else:
        path.write_text(doc,encoding='utf-8')


if __name__ == "__main__":
    charts_and_sizes()
    study()
    print("Checked six tables and two plots" if "--check" in sys.argv else
          "Wrote six tables and two plots")
