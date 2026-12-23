# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Equal total surcharge events. Times and all resource amounts are integral."""
from collections import deque
from bisect import bisect_left
import numpy as np


def check(t,a,v,price,single):
    if (len(t)!=len(a) or len(t)!=len(v) or any(y<=x for x,y in zip(t,t[1:]))
        or any(type(x) is not int for x in [*t,*a,*v,price,single]) or price<0):
        raise ValueError('integer record, strictly ordered candidates, nonnegative charge')
    if max(map(abs,a+v+[single]))*2+len(t)*price>=2**62:
        raise OverflowError('rescale the input to fit exact vector arithmetic')


def jump(t,width):
    """First later candidate far enough to follow each candidate."""
    if type(width) is not int or width<0:
        raise ValueError('nonnegative integer separation')
    j=0
    out=[]
    for i,x in enumerate(t):
        j=max(j,i+1)
        while j<len(t) and t[j]-x<width:
            j+=1
        out.append(j)
    return np.array(out+[len(t)],dtype=np.int64)


def suffix(v):
    high=None
    ids=[0]*len(v)
    for i in reversed(range(len(v))):
        if high is None or high<v[i]:
            high=v[i]
            pos=i
        ids[i]=pos
    return np.array(ids,dtype=np.int64)


def chain(t,start,end,count,rules):
    """Recover a chain attaining an endpoint score, with constraints (k,width)."""
    seq=[start]
    while len(seq)<count:
        j=seq[-1]+1
        for k,width in rules:
            if len(seq)>=k:
                j=max(j,bisect_left(t,t[seq[-k]]+width))
        if j>end:
            raise ArithmeticError('invalid certificate')
        seq.append(j)
    seq[-1]=end
    return seq


def solve(t,a,v,price,single,rules):
    """Maximum given single-event floor and two endpoint arrays.

    A rule (k,width) permits k events in any half-open interval of width.
    The caller includes all physical spacing requirements. Return indices
    for a crossing if it strictly beats the supplied single-event floor.
    """
    check(t,a,v,price,single)
    n=len(t)
    rules=tuple(rules)
    if any(type(k) is not int or k<1 for k,w in rules):
        raise ValueError('positive quotas')
    constraints=[(k,jump(t,w)) for k,w in rules if k<n]
    shift=jump(t,0)
    history=deque([np.arange(n)],maxlen=max([1]+[k for k,x in constraints]))
    ids=suffix(v)
    left=np.array(a,dtype=np.int64)
    right=np.array(v,dtype=np.int64)[ids]
    best=(single,None)
    depth=int(n>0)
    for rank in range(2,n+1):
        at=shift[history[-1]]
        for k,skip in constraints:
            if rank>k:
                np.maximum(at,skip[history[-k][:len(at)]],out=at)
        size=int(np.searchsorted(at,n))
        if size==0:
            break
        at=at[:size].copy()
        history.append(at)
        depth=rank
        score=left[:size]+right[at]
        i=int(np.argmax(score))
        val=int(score[i])+(rank-2)*price
        if val>best[0]:
            best=(val,(i,int(ids[at[i]]),rank))
    witness=chain(t,*best[1],rules) if best[1] else []
    return best[0],witness,depth


def pair_bounds(t,a,v,price,single,base,gap,k,width,continuous=False):
    """Short rule and long rule compared at the same endpoints AND rank."""
    check(t,a,v,price,single)
    if not 0<=base<=gap or k<1:
        raise ValueError('base separation and quota')
    n=len(t)
    if continuous:
        if n and (max(map(abs,t))+n*max(gap,width) >= 2**62):
            raise OverflowError('rescale time')
        times=np.array(t,dtype=np.int64)
    quick,normal,long=jump(t,gap),jump(t,base),jump(t,width)
    ids=suffix(v)
    left=np.array(a,dtype=np.int64)
    right=np.array(v,dtype=np.int64)[ids]
    start=np.arange(n)
    short=start
    hist=deque([start],maxlen=k)
    best=(single,None)
    for rank in range(2,n+1):
        short=quick[short]
        other=normal[hist[-1]]
        if rank>k:
            np.maximum(other,long[hist[-k][:len(other)]],out=other)
        at=np.maximum(short,other)
        if continuous:
            blocks,tail=divmod(rank-1,k)
            span=blocks*max(width,k*gap)+tail*gap
            np.maximum(at,np.searchsorted(times,times[:len(at)]+span),out=at)
        size=int(np.searchsorted(at,n))
        if not size:
            break
        short=short[:size].copy()
        hist.append(other[:size].copy())
        score=left[:size]+right[at[:size]]
        i=int(np.argmax(score))
        val=int(score[i])+(rank-2)*price
        if val>best[0]:
            best=(val,(i,int(ids[at[i]]),rank))
    if best[1]:
        return best[0],chain(t,*best[1],[(1,gap)]),chain(t,*best[1],[(1,base),(k,width)])
    return best[0],[],[]


def separation(t,a,v,price,single,gap):
    """Single minimum spacing benchmark by a maximum-weight path."""
    check(t,a,v,price,single)
    score=[]
    high=None
    b=single
    p=0
    for i,x in enumerate(t):
        while p<i and x-t[p]>=gap:
            high=score[p] if high is None else max(high,score[p])
            p+=1
        score.append(a[i] if high is None else max(a[i],high+price))
        if high is not None:
            b=max(b,high+v[i])
    return b
