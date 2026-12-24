"""Minimum binary orders in the delayed-total examples via every index-N kernel."""
from itertools import product
from model import folded,digits,verdict,L


def kernels(N):
    # Upper triangular column Hermite forms with positive diagonal.
    for a in range(1,N+1):
        if N%a:
            continue
        for c in range(1,N//a+1):
            if N%(a*c):
                continue
            for b,d,e in product(range(a),range(a),range(c)):
                yield a,b,c,d,e,N//(a*c)


def reduce(x,H):
    a,b,c,d,e,f=H
    i,j,k=x
    h,k=divmod(k,f)
    l,j=divmod(j-h*e,c)
    return (i-d*h-b*l)%a,j,k


def witness(H,diffs):
    a,b,c,d,e,f=H
    for (x,y,z),pair in diffs:
        if z%f:
            continue
        h=z//f
        if (y-e*h)%c==0 and (x-d*h-b*((y-e*h)//c))%a==0:
            # Confirm an actual oppositely decided pair, not just a difference.
            assert reduce(pair[0],H)==reduce(pair[1],H)
            return pair
    return None


def check(n,last=None):
    # n is the number of consecutive possible totals, inclusive.
    last=last or 5+n
    limits=(6,6,last)
    quota=(2,4,last-2)
    vectors=list(product(*(range(l+1) for l in limits)))
    good=[x for x in vectors if all(i>=r for i,r in zip(x,quota))]
    bad=[x for x in vectors if x not in good]
    diffs={}
    for p in good:
        for z in bad:
            if abs(sum(p)-sum(z))<n:
                diffs[tuple(i-j for i,j in zip(p,z))]=(p,z)
    # Directly verify both general constructions using every possible pair.
    for m,b,t in ((5,3,n),(8,4,1<<(n-1).bit_length())):
        assert not any(i%m==0 and j%b==0 and (i+j+k)%t==0 for i,j,k in diffs)
    items=sorted(diffs.items(),key=lambda kv:sum(map(abs,kv[0])))
    N=1<<(15*n-1).bit_length()
    tried=valid=0
    first=None
    for H in kernels(N):
        tried+=1
        if witness(H,items) is None:
            valid+=1
            if first is None:
                first=H
    if first is not None:
        for p in good:
            for z in bad:
                if abs(sum(p)-sum(z))<n:
                    assert reduce(p,first)!=reduce(z,first)
    assert valid or 32*(1<<(n-1).bit_length())==2*N
    print(n,15*n,N,tried,valid,N if valid else 2*N,first)
    return valid


def protocol_check():
    checks=0
    for x in product(*(range(l+1) for l in L)):
        T=sum(x)
        for lo in range(max(T-3,0),T+1):
            for hi in range(T,min(sum(L),lo+3)+1):
                for native in (False,True):
                    assert folded([(lo,hi)],[digits(x,native)],native)==verdict(x)
                    checks+=1
    print('All legal (count vector, interval, code) checks',checks)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print('n, unrestricted, next power, tried, valid, binary optimum, first valid H')
    nums=[check(n) for n in range(1,9)]
    assert nums[0]==nums[1]==nums[3]==nums[7]==0
    assert nums[2]>0 and min(nums[4:7])>0
    print('Fixed service policy with last limit 9')
    assert [check(n,9) for n in range(1,5)]==nums[:4]==[0,0,75,0]
    protocol_check()
