"""Deterministic worst-case recovery. Time and useful work are integer slots."""
from math import sqrt, ceil
from functools import lru_cache


def require(n, c, h, b, r=0):
    if not all(type(x) is int for x in (n,c,h,b,r)) or min(n,b,h,r)<0 or c<1:
        raise ValueError("expected nonnegative integer counts and a positive save time")


def layers(n, c, h, b, *, decisions=False):
    """Yield (credits, reserves, first moves). Each row indexed by faults, work.
    Reserve excludes hr for positive jobs. Decisions are optional and k=n
    means finish directly. No mutation of previously yielded rows.
    """
    require(n,c,h,b)
    actions = [list(range(n+1)) for _ in range(h+1)] if decisions else None
    old = [[f*i for i in range(n+1)] for f in range(h+1)]
    yield 0,old,actions
    for a in range(1,b+1):
        new = [[0]*(n+1)]
        actions = [list(range(n+1))] if decisions else None
        for f in range(1,h+1):
            same, less, finish = old[f], old[f-1], new[-1]
            row = [0]*(n+1)
            act = list(range(n+1)) if decisions else None
            if n:
                row[1] = 1+finish[1]
            j = 1
            for i in range(2,n+1):
                z = i + less[i]
                while j<i and j+same[j]<z:
                    j += 1
                val = i+finish[i]
                if j<i and c+same[j]<val:
                    val = c+same[j]
                    if decisions:
                        act[i] = i-j
                if j>1 and c+z-j+1<val:
                    val = c+z-j+1
                    if decisions:
                        act[i] = i-j+1
                row[i] = val
            new.append(row)
            if decisions:
                actions.append(act)
        old = new
        yield a,new,actions


def solve(n,c,h,b,r=0):
    """Exact reserve and one optimal first segment."""
    require(n,c,h,b,r)
    for _,values,policy in layers(n,c,h,b,decisions=True):
        pass
    return values[h][n]+(h*r if n else 0),policy[h][n]


def fixed(n,c,h,b,r=0):
    """Best repeated fixed list. Return (reserve, successful checkpoints)."""
    require(n,c,h,b,r)
    val = (h*(n+r) if n else 0,0)
    for m in range(1,min(n-1,b-h)+1):
        exposure = max(c+1,(n+m*c+m)//(m+1))
        val = min(val,(m*c+h*(exposure+r),m))
    return val


@lru_cache(None)
def beta(h):
    if h==0:
        return 0.
    a=beta(h-1)
    return (a+sqrt(a*a+8))/2


def lower_error(h):
    return h+1 if h else 0


def upper_error(h,c):
    return sum(1+1/c+(i/2-1/(i+1))/2 for i in range(1,h+1))


def two_fault_constant():
    z=sqrt(2)
    s=5*z/3
    g=beta(2)**2/2
    return (s-beta(2))*(beta(2)+g*s)**g/(s-z)**(1+g)


def phi(h,a):
    """Closed branches of the limit. Middle interval for h=2 via bisection."""
    if a<=0 or h<0:
        raise ValueError("positive scaled budget required")
    z=beta(h)
    if a>=z:
        return z
    if a<=sqrt(2):
        return h/a+h*a/(h+1)
    if h!=2:
        raise NotImplementedError("use enclosures for the inner intervals above two faults")
    g=z*z/2
    K=two_fault_constant()
    lo,hi=z,5*sqrt(2)/3
    for _ in range(60):
        s=(lo+hi)/2
        if (s-z)*(z+g*s)**g < K*(s-a)**(1+g):
            lo=s
        else:
            hi=s
    return (lo+hi)/2


def fixed_limit(h,a):
    x=min(sqrt(h),a)
    return x+h/x if h else 0.


def uncapped(n,c,h):
    """No quota. Each row is filled left to right, earlier entries suffice."""
    require(n,c,h,0)
    prev = [0]*(n+1)
    for f in range(h):
        row=[0]*(n+1)
        j=1
        for i in range(1,n+1):
            z=i+prev[i]
            while j<i and j+row[j]<z:
                j+=1
            best=z
            if j<i:
                best=min(best,c+row[j])
            if j>1:
                best=min(best,c+z-j+1)
            row[i]=best
        prev=row
    return prev[n]
