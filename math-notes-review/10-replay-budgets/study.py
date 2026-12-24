"""Regenerate every numerical exhibit and both vector plots. No packages."""
import argparse
import csv
from fractions import Fraction
from io import StringIO
from math import comb,sqrt
from pathlib import Path
from functools import lru_cache
from replay import (Model, candidates, mean_best, adaptive, fixed, reserve,
                    fixed_reserve, trace, evaluate, guarded)

HERE=Path(__file__).resolve().parent
M=Model()
S,B=60,8


def vec(z):
    return ' '.join(map(str,z))


def table(cols, rows):
    stream=StringIO()
    w=csv.writer(stream,lineterminator='\n')
    w.writerow(cols.split())
    for row in rows:
        w.writerow(format(x,'.12g') if isinstance(x,float) else x for x in row)
    return stream.getvalue()


def frozen(M,K,n,s,b):
    """A frozen policy reevaluated under varying interruption probability.
    Returns exact probability and unconditional expected attempts charged by
    the stopping point. Stop as soon as remaining time is inadequate.
    """
    c,r,P,Q=M.c,M.r,M.P,M.Q
    U=Q-P
    @lru_cache(None)
    def f(n,s,b):
        if s<0:
            return 0,0
        k=K[b][s][n]
        L=k+c*(k<n)
        success=attempts=0
        for j in range(1,min(L,s-r)+1):
            x,y=f(n,s-j-r,b-(j>k))
            weight=U**(j-1)*P*Q**r
            success+=weight*x
            attempts+=weight*y
        if k==n:
            success+=U**n*Q**s
        else:
            x,y=f(n-k,s-c,b-1)
            success+=U**L*x
            attempts+=U**L*y+U**k*Q**(n+s-k)
        return success,attempts
    return tuple(Fraction(x,Q**(n+s)) for x in f(n,s,b))


def lineplot(xy, colors, xmax, ymax, xlabel, ylabel, xt, yt):
    result=[r'\setlength{\unitlength}{1pt}\begin{picture}(403,178)(-36,-30)\footnotesize']
    def put(x,y,s,align='c'):
        result.append(r'\put(%.2f,%.2f){\makebox(0,0)[%s]{%s}}'%(x,y,align,s))
    put(0,141,ylabel,'l')
    X,Y=332/xmax,122/ymax
    for h in range(0,ymax+1,yt):
        result.append(r'{\color[gray]{0.85}\put(0,%.2f){\line(1,0){332}}}'%(h*Y))
        put(-5,h*Y,str(h),'r')
    for i in range(0,xmax+1,xt):
        put(i*X,-10,str(i))
    put(166,-24,xlabel)
    for j,((label,points),color) in enumerate(zip(xy,colors)):
        result.append(r'{\color[HTML]{'+color+r'}\linethickness{0.85pt}')
        put(150+79*j,141,r'\textbf{'+label+'}')
        for (x,y),(u,v) in zip(points, points[1:]):
            result.append(r'\qbezier(%.2f,%.2f)(%.2f,%.2f)(%.2f,%.2f)'%(
                         x*X,y*Y,(x+u)*X/2,(y+v)*Y/2,u*X,v*Y))
        result.append('}')
    return '\n'.join(result+[r'\end{picture}',''])


def run():
    files={}
    F,K=adaptive(M,S,B)
    D=fixed(M,S,B)
    U=fixed(M,S,B,True)
    mu,z=mean_best(M)
    base=evaluate(M,z,S,B-len(z)+1)
    lines=[]
    for s in range(S+1):
        scale=M.Q**(M.n+s)
        for b in range(B+1):
            p=F[b][s][-1]
            d,y=D[b][s]
            v=U[b][s][0]
            assert p>=d and v>=d
            actual,attempts=frozen(M,K,M.n,s,b)
            assert actual==Fraction(p,scale)
            lines.append((s,b,2*(M.n+s),d/scale,v/scale,p/scale,100*(p-d)/scale,
                          float(attempts),vec(y),vec(trace(M,K,M.n,s,b)),
                          base[b-len(z)+1][s]/scale if b>=len(z)-1 else '',
                          d,p,scale))
    files['frontier.csv']=table('slack cap minutes fixed free_retries adaptive gain_pp expected_attempts fixed_plan nominal_path mean_plan_fixed fixed_num adaptive_num denominator',lines)
    colors=['A54400','1E567D','00735D']
    files['frontier.tex']=lineplot([(name,[(2*row[0],row[j]*100) for row in lines if row[1]==B])
        for name,j in [('Mean plan',10),('Fixed',3),('Adaptive',5)]],colors,120,100,
        'Slack above 180 minutes (min)','Success (\\%)',20,20)
    rows=[]
    for b in range(B+1):
        for target in (50,75,80,90,95,99):
            def crossing(vals):
                return next((2*(M.n+s) for s,v in enumerate(vals)
                             if 100*v>=target*M.Q**(M.n+s)), '')
            rows.append((b,target,crossing([D[b][s][0] for s in range(S+1)]),
                crossing([U[b][s][0] for s in range(S+1)]),
                crossing([F[b][s][-1] for s in range(S+1)])))
    files['targets.csv']=table('cap target_percent fixed_minutes free_retries_minutes adaptive_minutes',rows)
    W=reserve(M,5,16)
    rows=[]
    for h in range(1,6):
        for b in range(17):
            rows.append((h,b,fixed_reserve(M,h,b),W[h][b][M.n]))
    files['reserve.csv']=table('failures cap fixed_slack adaptive_slack',rows)
    files['reserve.tex']=lineplot([(name,[(row[1],row[j]) for row in rows if row[0]==2])
        for name,j in [('Fixed',2),('Adaptive',3)]],colors,16,200,
        'Attempt cap','Slack (slots)',2,40)
    rows=[]
    for h in range(1,3):
        G,L=guarded(M,S,B,h)
        for b in range(B+1):
            for s in range(S+1):
                if G[b][s][-1] is None:
                    continue
                x=G[b][s][-1]
                y=F[b][s][-1]
                assert x<=y
                den=M.Q**(M.n+s)
                rows.append((h,b,s,x/den,100*(y-x)/den,int(x==y),
                             vec(trace(M,L,M.n,s,b)),x,den))
    files['guarded.csv']=table('failures cap slack guarded penalty_pp exact_tie nominal_path guarded_num denominator',rows)
    rows=[]
    for s in (23,24,30,36,40,42,45,48,54,60):
        for b in (3,5,8):
            for Q in (192,128,96,80,64,48,32,16):
                p,w=frozen(Model(Q=Q),K,M.n,s,b)
                rows.append((s,b,Q,float(p),float(w),p.numerator,p.denominator))
    files['shift.csv']=table('slack cap inverse_hazard success expected_attempts numerator denominator',rows)
    rows=[]
    for c,r in [(1,3),(2,3),(3,3),(2,0),(2,4),(2,6)]:
        L=Model(c=c,r=r)
        if L==M:
            G,J,E=F,K,D
        else:
            G,J=adaptive(L,45,B)
            E=fixed(L,45,B)
        for s in (18,24,30,36,42,45):
            for b in (3,5,8):
                den=M.Q**(M.n+s)
                rows.append((c,r,s,b,E[b][s][0]/den,G[b][s][-1]/den,
                             vec(trace(L,J,M.n,s,b))))
    files['timing.csv']=table('save recovery slack cap fixed adaptive nominal_path',rows)
    rows=[]
    beta=0
    for h in range(1,101):
        beta=(beta+sqrt(beta**2+8))/2
        rows.append((h,beta,2*sqrt(h),100*(1-beta/(2*sqrt(h)))))
    files['limits.csv']=table('failures adaptive fixed percentage_reduction',rows)
    rows=[]
    for i in range(B+1):
        rows.append((i,comb(M.n-1,i),len(list(candidates(M.n,M.c,i)))))
    files['search.csv']=table('saves compositions candidates',rows)
    a=Model(4,2,0,1,5)
    rows=[]
    for k in range(1,4):
        v=evaluate(a,(k,4-k),14,4)
        for s in range(2,15):
            for b in range(1,6):
                val=v[b-1][s]
                rows.append((k,4-k,s,b,val,a.Q**(a.n+s),val/a.Q**(a.n+s)))
    files['tail.csv']=table('first tail slack cap numerator denominator success',rows)
    rows=[]
    for s in range(0,46):
        k=K[B][s][-1]
        rows.append((s,k,vec(trace(M,K,M.n,s,B))))
    files['restart.csv']=table('slack first_move nominal_path',rows)
    return files


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    print('Checking numerical exhibits' if args.check else 'Regenerating numerical exhibits',flush=True)
    for name,body in run().items():
        if args.check:
            if (HERE/name).read_text()!=body:
                raise ValueError('mismatch '+name)
        else:
            (HERE/name).write_text(body)
        print(name, 'rows' if name.endswith('.csv') else 'drawing lines',body.count('\n')-1)
