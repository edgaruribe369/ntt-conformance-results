"""Two-date clustered inspection game. Exact arithmetic, Python standard library."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from math import comb
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'14-restore-audits'))
from drill import partitions,profiles,game,solve,miss


def flip(p):
    return tuple(sorted((b,a,c) for a,b,c in p))


def canonical(p):
    return min(tuple(sorted(p)),flip(p))


def permutations(seq):
    if not seq:
        yield ()
        return
    for z in sorted(set(seq)):
        v=list(seq)
        v.remove(z)
        for tail in permutations(tuple(v)):
            yield (z,)+tail


def pairs(n,allowed):
    """A common permutation inside each archive, plus a common date reversal."""
    out=set()
    for a,b in combinations_with_replacement(allowed,2):
        for v in permutations(b):
            for common in product(*(range(max(0,i+j-n),min(i,j)+1) for i,j in zip(a,v))):
                out.add(canonical(tuple(zip(a,v,common))))
    return tuple(sorted(out))


def choose(a,b):
    return comb(a,b) if 0<=b<=a else 0


@lru_cache(None)
def local(n,s,x):
    """Count safe simultaneous samples, normalizing by all pairs of shape s."""
    a,b,c=s
    u,v,h=x
    g=n-u-v+h
    den=comb(n,c)*comb(n-c,a-c)*comb(n-a,b-c)
    if g<c:
        return Q(0)
    num=comb(g,c)*sum(choose(g-c,z)*choose(v-h,a-c-z)*choose(n-v-c-z,b-c)
                      for z in range(a-c+1))
    return Q(num,den)


@lru_cache(maxsize=180000)
def align(n,s,x):
    if not s:
        return Q(1)
    total=Q(0)
    for item,mult in Counter(x).items():
        p=local(n,s[0],item)
        if p:
            tail=list(x)
            tail.remove(item)
            total+=mult*p*align(n,s[1:],tuple(tail))
    return total/len(s)


@lru_cache(maxsize=100000)
def risk(n,s,x):
    a=align(n,s,x)
    return a if x==flip(x) else (a+align(n,s,flip(x)))/2


def certify(rows,cols,n):
    M=[[risk(n,s,x) for x in cols] for s in rows]
    val,p,d=game(M)
    assert all(sum(M[i][j]*w for i,w in p.items())<=val for j in range(len(cols)))
    assert all(sum(M[i][j]*w for j,w in d.items())>=val for i in range(len(rows)))
    return val,{rows[i]:v for i,v in p.items()},{cols[j]:v for j,v in d.items()}


def grids(m,n,setup,cap,budget,k):
    allowed=profiles(m,n,setup,cap,budget)
    rows=pairs(n,allowed)
    cols=pairs(n,tuple(partitions(k,m,n)))
    return rows,cols


def compact(p):
    return ' '.join(''.join(map(str,row)) for row in p)


def study(m,n,setup,cap,budget,k):
    v=solve(m,n,setup,cap,budget,k)[0]
    rows,cols=grids(m,n,setup,cap,budget,k)
    print((m,n,setup,cap,budget,k),len(rows),len(cols),'single',v,float(v),'independent',v**2)
    for change in range(k+1):
        X=[x for x in cols if sum(h for _,_,h in x)>=k-change]
        val,p,d=certify(rows,X,n)
        fixed=min(max(risk(n,s,x) for x in X) for s in rows)
        print('change',change,len(X),val,round(float(val),6),len(p),len(d),'fixed',fixed,flush=True)
        if change==k:
            assert val==v*v


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    study(*map(int,sys.argv[1:])) if len(sys.argv)>1 else study(4,4,2,3,11,3)
