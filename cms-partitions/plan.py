"""Complete DER objects, integer byte accounting. Inputs are modeled lengths."""
# SPDX-License-Identifier: MIT
from functools import lru_cache
from itertools import accumulate

OLD,NEW,HIGH=475,1224,1704
LIMIT=1048576

def tlv(x):
    return x+2+(0 if x<128 else (x.bit_length()+7)//8)

def length(p,x):
    info=tlv(11+32+tlv(p))
    return tlv(13+tlv(tlv(3+tlv(x)+info+18)))

def groups(n,m):
    q,r=divmod(n,m)
    return [(q,m-r),(q+1,r)] if r else [(q,m)]

def metrics(n,m,d,p):
    up=down=other=0
    for s,r in groups(n,m):
        b=length(p,s*d)
        up+=b*r
        down+=b*s*r
        other+=s*(s-1)*r
    return up,down,other

def cost(n,m,d,p,a):
    return sum(r*(a+s)*length(p,s*d) for s,r in groups(n,m))

def choose(n,d,p,a,affine=False):
    if affine:
        return min(range(1,n+1),key=lambda m:a*(p+101)*m+
                   d*sum(r*s*s for s,r in groups(n,m)))
    return min(range(1,n+1),key=lambda m:cost(n,m,d,p,a))

@lru_cache(None)
def breaks(x):
    # Find every jump in outer or nested header length as the payload grows.
    pos=1
    out=[]
    overhead=lambda p:length(p,x)-p
    while overhead(pos)<overhead(LIMIT):
        lo,hi=pos,LIMIT
        while lo+1<hi:
            mid=(lo+hi)//2
            if overhead(mid)>overhead(pos):
                hi=mid
            else:
                lo=mid
        pos=hi
        out.append(pos)
    return out

def intervals(n,a):
    starts={1,LIMIT+1}
    for d in OLD,NEW:
        for s in range(1,n+1):
            starts.update(breaks(s*d))
    starts=sorted(starts)

    def split(lo,hi,base):
        def winners(p):
            return tuple(1+min(range(n),key=lambda i:row[i]+(i+1)*a*p)
                         for row in base)
        pair=winners(lo)
        if pair==winners(hi):
            yield lo,hi,*pair
        else:
            mid=(lo+hi)//2
            yield from split(lo,mid,base)
            yield from split(mid+1,hi,base)

    for lo,end in zip(starts,starts[1:]):
        base=[[cost(n,m,d,lo,a)-(a*m+n)*lo for m in range(1,n+1)] for d in (OLD,NEW)]
        yield from split(lo,end-1,base)

def bounds(widths,p,a):
    """Sorted contiguous upper witness and rearrangement lower bound."""
    d=sorted(widths,reverse=True)
    pre=list(accumulate(d,initial=0))
    low=[0]
    upper=[(0,())]
    for j in range(1,len(pre)):
        lows=[]
        highs=[]
        for i in range(j):
            s=j-i
            x=pre[j]-pre[i]
            xmin=pre[-1]-pre[-1-s]
            lows.append(low[i]+(a+s)*(x+length(p,xmin)-xmin))
            highs.append((upper[i][0]+(a+s)*length(p,x),upper[i][1]+(s,)))
        low.append(min(lows))
        upper.append(min(highs))
    return low[-1],*upper[-1]
