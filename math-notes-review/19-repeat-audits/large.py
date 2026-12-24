"""Risk of a specific two-day implementation of the 80-unit static optimum under turnover."""
import csv
from io import StringIO
from paired import pairs, partitions, solve, miss, risk, Q, canonical, compact, Path
from static import optimize, frontier
import sys


def profile():
    plans=frontier(10,8,2,3,5,65)
    v,p,_,_=optimize(8,plans,5)
    assert v==Q(1,315368)
    return {canonical(tuple((a,b,0) for a,b in plans[u])):w for u,w in p.items()}


def compute():
    measure=profile()
    assert sum(measure.values())==1
    v,p,_,_=solve(10,8,3,5,65,5)
    def single(z):
        return sum(w*miss(8,t,tuple(z)) for t,w in p.items())
    X=pairs(8,tuple(partitions(5,10,8)))
    output=StringIO()
    wr=csv.writer(output,lineterminator='\n')
    wr.writerow(('changes','history','coordinated','independent'))
    values=[]
    for x in X:
        a,b,h=zip(*x)
        r=sum(w*risk(8,s,x) for s,w in measure.items())
        iid=single(a)*single(b)
        values.append((5-sum(h),r,iid,x))
        wr.writerow((5-sum(h),compact(x),r,iid))
    for c in range(6):
        block=[(r,i,x) for j,r,i,x in values if j<=c]
        worst,_,x=max(block)
        assert max(i for _,i,_ in block)==v**2
        if not c:
            assert worst==Q(1,315368)
        print('changes',c,'histories',len(block),'upper',worst,float(worst),'independent',float(v**2),compact(x))
    return output.getvalue()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    path=Path(__file__).with_name('large.csv')
    data=compute()
    if sys.argv[1:]==['--build']:
        path.write_text(data)
    else:
        assert path.read_text()==data
