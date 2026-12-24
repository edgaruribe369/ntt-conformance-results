"""Build the exact audit tables and vector drawings. Requires only Python 3.10+."""
from pathlib import Path
import csv
import sys
from fractions import Fraction as Q
from io import StringIO
from drill import (solve, profiles, partitions, miss, game, pooled, dot,
                   hierarchy, uniform_loss)

ROOT = Path(__file__).resolve().parent
A = (5,5,4,3,3,3,3,3,3,3)
B = (5,5,5,5,5,4,3,3,3,0)
MIX = {A:Q(5,8),B:Q(3,8)}


def code(t):
    return "-".join(str(x) for x in t if x) or "0"


def cert(p):
    return "|".join(f"{code(t)}:{w}" for t,w in sorted(p.items()))


def write(name,cols,rows):
    text = StringIO()
    writer = csv.writer(text,lineterminator="\n")
    writer.writerow(cols.split())
    writer.writerows(rows)
    file = ROOT/name
    if "--check" in sys.argv:
        if file.read_text() != text.getvalue():
            raise ValueError("replication mismatch: "+name)
    else:
        file.write_text(text.getvalue())


def scales():
    with (ROOT/"inputs.csv").open() as f:
        items = list(csv.DictReader(f))
    rows = []
    for source in items:
        n,gb,price,storage = [Q(source[k]) for k in
                             ["points","gb_each","evaluation_usd","storage_usd_per_gb"]]
        rows.append((source["resource"], n*gb,n*price,n*gb*storage,n*(price+gb*storage)))
    if sum(t[-1] for t in rows)!=Q(105,2):
        raise ArithmeticError("source arithmetic")
    write("scale.csv","resource total_gb evaluation_usd storage_usd subtotal_usd",rows)


def one_drop(ts,xs):
    M = [[uniform_loss(8,t,x) for x in xs] for t in ts]
    val,p,q = game(M)
    fixed = min((max(row),t) for row,t in zip(M,ts))
    return val,{ts[i]:w for i,w in p.items()},{xs[j]:w for j,w in q.items()},fixed


def budget():
    rows,series = [],[[],[],[]]
    for b in (40,50,55,*range(60,71),75,80):
        ts = profiles(10,8,3,5,b)
        xs = tuple(partitions(5,10,8))
        for rule in ("complete","one_random","one_selective"):
            if rule=="one_random":
                v,p,q,(f,t) = one_drop(ts,xs)
            else:
                v,p,q,(f,t) = solve(10,8,3,5,b,5,int(rule=="one_selective"))
            rows.append((b,rule,len(ts),v,f,code(t),cert(p),cert(q)))
            if 60<=b<=70:
                u = (b-60)/10
                if rule=="complete":
                    series[0].append((u,float(v)*10))
                    series[1].append((u,float(f)*10))
                if rule=="one_random":
                    series[2].append((u,float(v)*10))
    write("budget.csv","budget policy plans optimum fixed fixed_plan monitor lower_bound",rows)
    render(ROOT,range(60,71),range(0,11,2),"Hard budget (tokens)","Risk (\\%)",
           ["Mixed","Fixed","One random loss"],series,"budget.tex")


def comparison():
    rows = []
    for cap in range(2,9):
        val,p,q,(f,t) = solve(10,8,3,cap,65,5)
        rows.append((cap,len(profiles(10,8,3,cap,65)),val,f,code(t),cert(p),cert(q)))
    write("cap.csv","cap plans optimum fixed fixed_plan monitor lower_bound",rows)
    vals = []
    for k in range(1,11):
        for name,fn in (("complete",lambda t,x:miss(8,t,x)),
                        ("one_random",lambda t,x:uniform_loss(8,t,x)),
                        ("one_selective",lambda t,x:miss(8,t,x,1))):
            v,x = max((sum(prob*fn(t,y) for t,prob in MIX.items()),y)
                    for y in partitions(k,10,8))
            vals.append((k,name,v,code(x)))
    write("sensitivity.csv","K policy worst pattern",vals)


def certificate():
    val,p,q,_ = solve(10,8,3,5,65,5)
    xs = tuple(partitions(5,10,8))
    rows,segments = [],[]
    for x in xs:
        a,b = miss(8,A,x),miss(8,B,x)
        rows.append((code(x),a,b,p[A]*a+p[B]*b,MIX[A]*a+MIX[B]*b,q.get(x,0)))
        segments.append((a,b))
    write("patterns.csv","pattern A B exact simple lower_weight",rows)
    ts = profiles(10,8,3,5,65)
    info = []
    for t in ts:
        payoff = [miss(8,t,x) for x in xs]
        dual = sum(q.get(x,0)*w for x,w in zip(xs,payoff))
        if dual<val or (t in p and dual!=val):
            raise ArithmeticError("invalid lower bound")
        info.append((code(t),sum(t),sum(i>0 for i in t),p.get(t,0),max(payoff),dual,*payoff))
    write("profiles.csv","profile checked opened weight worst dual "+" ".join(map(code,xs)),info)
    grid = sorted(set([Q(j,40) for j in range(41)]+[p[A]]))
    lines = [[],[],[]]
    for r in grid:
        values = [r*a+(1-r)*b for a,b in segments]
        for s,w in zip(lines,[values[0],values[-1],Q(1,20)]):
            s.append((float(r),float(w)/.12))
    render(ROOT,range(0,101,20),range(0,13,2),"Share of profile A (percent)","Risk (\\%)",
           ["Together","Separate","Limit"],lines,"mixture.tex")


def levels():
    rows = []
    for k,g in ((5,0),(5,1),(8,0)):
        for j in range(k+1):
            lo,hi,r,c=hierarchy(10,8,3,5,65,k,j,g)
            rows.append((k,g,j,r,c,lo,hi))
    write("hierarchy.csv","K grace anchor profiles patterns lower upper",rows)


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
        lines.append(r'\put(%d,141){\makebox(0,0)[l]{\textbf{%s}}}'%(77+i*99,name))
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



if __name__=="__main__":
    scales()
    budget()
    comparison()
    certificate()
    levels()
    print(("Checked" if "--check" in sys.argv else "Wrote")+" seven tables and two plots")
