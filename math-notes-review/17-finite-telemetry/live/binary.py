"""Binary group restriction in the supplementary quota model.

Only the standard library and audit_total.py are required. Run with
python3 -B binary.py. Exhaustive counts concern abstract report states.
"""
from audit_total import forms, reduce_label, verdict, vectors


def fixture(k):
    q=4**k
    a=(q-1)//3
    return q,a,(a+1,)*3,(2,a-1,a-1)


def direct(k):
    """Explicitly compare decisions at equal total for each index."""
    q,a,L,r=fixture(k)
    boxes=[(x[:2],sum(x),verdict(x,r)) for x in vectors(L)]
    counts=[]
    for index in (q-1,q,2*q):
        valid=tried=0
        for (m,_),(u,n) in forms(index,2):
            seen={}
            tried+=1
            for (x,y),T,ok in boxes:
                carry,b=divmod(y,n)
                key=(T,(x-u*carry)%m,b)
                if seen.setdefault(key,ok)!=ok:
                    break
            else:
                valid+=1
        assert (valid==0)==(index==q)
        counts.append((index,tried,valid))
    # Test the stated encoders directly, without using Hermite normal forms.
    for m,n in ((a,3),(q//2,4)):
        seen={}
        for (x,y),T,ok in boxes:
            assert seen.setdefault((T,x%m,y%n),ok)==ok
    print("q",q,"vectors",len(boxes),"(index, kernels, correct)",counts)


def centered(x,m):
    return (x+m//2)%m-m//2


def separate(v,L,r):
    """Produce actual legal pass/failure counts with equal total."""
    for sign in (1,-1):
        delta=tuple(sign*t for t in v)
        p=tuple(max(t,b) for t,b in zip(delta,r))
        f=tuple(t-d for t,d in zip(p,delta))
        if all(0<=x<=u and 0<=y<=u for x,y,u in zip(p,f,L)):
            if verdict(p,r) and not verdict(f,r):
                return p,f
    return None


def witnesses(k):
    """For every index-q kernel, produce one genuine opposite-verdict pair."""
    q,a,L,r=fixture(k)
    count=0
    for H in forms(q,2):
        (m,_),(u,n)=H
        # Search small multiples of column two, reduced by column one.
        choices=[(m,0)]+[(centered(j*u,m),j*n) for j in range(1,5)]
        for x,y in choices:
            pair=separate((x,y,-x-y),L,r)
            if pair:
                p,f=pair
                assert sum(p)==sum(f)
                assert reduce_label(p[:2],H)==reduce_label(f[:2],H)
                count+=1
                break
        else:
            raise AssertionError((k,H))
    assert count==2*q-1
    return count


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    direct(2)
    direct(3)
    total=sum(witnesses(k) for k in range(2,8))
    print("Explicit collisions at index q, k=2..7",total)
    assert total==43674

