"""Exact finite parity checks for two labelled quantum measurements.

Python 3.10+, standard library only. Input m means p=1/m^2. All ranking
and list-optimality comparisons use integers and quadratic surds.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import comb, isqrt
import argparse


def sign(a,b):
    """Sign of a + b sqrt(2) over the integers."""
    if a*a > 2*b*b:
        return 1 if a>0 else -1
    return (b>0)-(b<0)


def row(k,m):
    """Twice the best half-list mass times m^k, and the two central weights.

    There are k active measurements. Inactive bits can be forgotten because
    they repeat each active sign word equally. At k=0 split the atom in half.
    """
    if k==0:
        return 1,1,1
    mass=0
    weight=(m+2)**k
    width=1
    for j in range((k+1)//2):
        mass += 2*width*weight
        width=width*(k-j)//(j+1)
        weight=weight*(m-2)//(m+2)
    if k%2==0:
        mass+=width*weight
        left=weight
    else:
        left=weight*(m+2)//(m-2)
    return mass,left,weight


def parallel(n,m,rows):
    """Return distance numerator over (4m)^n. Check the maximizing list."""
    total=left=right=0
    # Horner evaluation of the active-label binomial sum.
    for k in range(n+1):
        a,b,c=rows[k]
        w=comb(n,k)
        total=2*m*total+w*a
        left=m*left+w*b
        right=m*right+w*c
    # Concavity and the two adjacent discrete slopes certify global optimality.
    if not left>=(2*m)**n>=right:
        raise ValueError(f"Half-list failed the slope test for m={m}, n={n}")
    gap=total-(4*m)**n
    assert gap>=0 and gap%2==0
    return gap//2


def perpendicular(n,m):
    """Return (a,b) for the distance (a + b sqrt(2))/(4m)^n."""
    u=1
    v=a=b=0
    for _ in range(n):
        u,v=m*u+2*v,u+m*v
    neutral=m**n
    width=1
    for j in range(n+1):
        if sign(u-neutral,v)<=0:
            break
        a+=width*(u-neutral)
        b+=width*v
        # Multiply by (m-sqrt(2))/(m+sqrt(2)), an exact step until j=n.
        u,v=((m*m+2)*u-4*m*v)//(m*m-2), ((m*m+2)*v-2*m*u)//(m*m-2)
        width=width*(n-j)//(j+1)
    return a<<n,b<<n


def first_failure(m):
    """Return the first length violating the alternating prediction."""
    if m<4:
        raise ValueError("Specify an integer m>=4")
    rows=[row(0,m)]
    for n in range(1,m+1):
        rows.append(row(n,m))
        d=parallel(n,m,rows)
        a,b=perpendicular(n,m)
        order=sign(d-a,-b)
        if order!=(-1)**n:
            return n,order
    raise ArithmeticError("No failure within the certified search range")


def segment(n,m,h):
    """Joint score at list length h and marginal for adding entry h.

    Lists are zero indexed for the marginal. In each label row, ell denotes
    the number of minority signs at rank h. 'count' and 'mass' accumulate
    complete layers strictly below ell (omitting inactive signs).
    """
    end=1<<n
    assert 0<=h<end
    start=ell=count=mass=value=slope=0
    width=weight=ways=1
    for k in range(n+1):
        if k:
            ways=ways*(n-k+1)//k
            left=width*ell//(k-ell)
            width+=left
            count=2*count-left
            weight*=m+2
            mass=2*m*mass-left*weight
            # The same rank fraction in a fair binomial row advances the
            # boundary by zero or one minority sign when the row grows.
            if (count+width)<<(n-k)<=h:
                count+=width
                mass+=width*weight
                weight=weight*(m-2)//(m+2)
                width=width*(k-ell)//(ell+1)
                ell+=1
        lo=count<<(n-k)
        hi=(count+width)<<(n-k)
        assert lo<=h<hi
        start=max(start,lo)
        end=min(end,hi)
        value=m*value+ways*((mass<<(n-k))+(h-lo)*weight)
        slope=m*slope+ways*weight
    return value-h*(2*m)**n,slope-(2*m)**n,start,end


def full_search(n,m):
    """Return (optimal list length, parallel distance numerator over (4m)^n)."""
    if m<3 or n<1:
        raise ValueError("Require m>=3 and n>=1")
    lo,hi=0,1<<n
    while lo<hi:
        h=(lo+hi)//2
        value,slope,start,end=segment(n,m,h)
        if slope>0:
            lo=end
        elif slope<0:
            hi=start
        else:
            lo=hi=h
    assert lo==hi and 0<lo<1<<n
    before,left,_,_=segment(n,m,lo-1)
    value,right,_,_=segment(n,m,lo)
    assert before+left==value and left>=0>=right
    return lo,value


def floor12(a,b,den):
    scale=10**12
    u,v=a*scale,b*scale
    root=isqrt(2*v*v)
    q=(u+(root if v>=0 else -root-1))//den
    return f"{q//scale}.{q%scale:012d}"


def late(n,m):
    """One exact comparison, with display values truncated to 12 places."""
    h,d=full_search(n,m)
    a,b=perpendicular(n,m)
    den=(4*m)**n
    return (m,n,sign(d-a,-b),floor12(d,0,den),floor12(a,b,den),
            floor12(h,0,1<<n))


def self_test():
    """Cross-check by sorting every active-label row and scanning all ranks."""
    for m in (3,5,50):
        for n in range(1,9):
            totals=[0]*(1<<n)
            for k in range(n+1):
                ranks=[]
                for word in range(1<<n):
                    j=(word% (1<<k)).bit_count()
                    ranks.append(comb(n,k)*m**(n-k)*(m+2)**(k-j)*(m-2)**j)
                totals=[a+b for a,b in zip(totals,sorted(ranks,reverse=True))]
            score=best=0
            for z in totals:
                score+=z-(2*m)**n
                best=max(best,score)
            assert score==0 and best==full_search(n,m)[1]
            if m==50:
                assert best==parallel(n,m,[row(k,m) for k in range(n+1)])
            # Direct multiplication in Z[sqrt(2)] for each sign word.
            a=b=0
            for word in range(1<<n):
                u,v=1,0
                for i in range(n):
                    y=1-2*((word>>i)&1)
                    u,v=m*u+2*y*v,m*v+y*u
                if sign(u-m**n,v)>0:
                    a+=u-m**n
                    b+=v
            assert perpendicular(n,m)==(a<<n,b<<n)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m",nargs="*",type=int,default=[4,10,20,50,100,200,500,1000])
    parser.add_argument("--late",action="store_true",
                        help="print selected exact later comparisons at m=50")
    args=parser.parse_args()
    self_test()
    if args.late:
        print("m,n,sign_parallel_minus_perpendicular,parallel,perpendicular,list_fraction")
        for length in [7,8,9,10,69,70,71,72,699,700,701,1199,1200,1201]:
            print(*late(length,50),sep=",")
    else:
        print("m,first_failure,initial_switches,sign_at_failure")
        for strength in args.m:
            n,s=first_failure(strength)
            print(strength,n,n-2,s,sep=",")
