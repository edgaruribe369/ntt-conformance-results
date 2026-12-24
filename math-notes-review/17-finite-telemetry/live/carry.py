"""The general common-slack carry law and a monotone decoder. Standard library."""
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from quota import Quotas


def encode(x,r,s):
    q,t=divmod(sum(x),sum(r)+s)
    return t,tuple((v-q*a)%s for v,a in zip(x[:-1],r))


def add(left,right,r,s):
    t,u=left
    v,w=right
    carry,n=divmod(t+v,sum(r)+s)
    return n,tuple((a+b-carry*k)%s for a,b,k in zip(u,w,r))


def lift(state,r,s):
    """Return the passing vector when one exists, or None."""
    R=sum(r)
    M=R+s
    t,a=state
    u=a+((t-sum(a))%s,)
    lo,hi=0,(R+len(r)*(s-1)-t)//M
    while lo<=hi:
        q=(lo+hi)//2
        y=tuple(v+(b+(q-1)*v)%s for b,v in zip(u,r))
        gap=sum(y)-t-q*M
        if gap>0:
            lo=q+1
        elif gap<0:
            hi=q-1
        else:
            return y
    return None


def verify():
    n=points=wide=states=0
    for d in range(1,5):
        for s in range(1,6):
            for r in product(range(1,4),repeat=d):
                L=tuple(a+s-1 for a in r)
                ref=Quotas(L,r)
                classes={}
                n+=1
                wide+=int(d*(s-1)>=sum(r)+s)
                prefix=tuple((-11)**(i+3) for i in range(d))
                prev=encode(prefix,r,s)
                for x in product(*(range(b+1) for b in L)):
                    code=encode(x,r,s)
                    suffix=tuple(a-b for a,b in zip(x,prefix))
                    assert add(prev,encode(suffix,r,s),r,s)==code
                    assert lift(code,r,s)==(x if all(v>=a for v,a in zip(x,r)) else None)
                    recovered=(sum(x),tuple(v%s for v in x[:-1]))
                    assert classes.setdefault(code,recovered)==recovered
                    points+=1
                assert len(classes)==len(set(classes.values()))==ref.states
                states+=len(classes)
    print("Common-slack boxes, long intervals, legal vectors, states:",n,wide,points,states)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
