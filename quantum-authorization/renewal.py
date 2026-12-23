# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Freshness model for serialized commands. Cuts are global exclusive ends."""
from collections import deque
from heapq import merge


def check(rows, grace=0, age=None):
    if type(grace) is not int or grace < 0 or (age is not None and
            (type(age) is not int or age < 0)):
        raise ValueError("nonnegative integer grace and optional age required")
    for row in rows:
        if (not row or any(type(a) is not int or type(b) is not int or a>=b
                           for a,b in row) or any(y>=x for (_,y),(x,_) in zip(row,row[1:]))):
            raise ValueError("strictly separated commands required within every request")


def greedy(rows, threshold, mode='online'):
    """Online limits time to last start. Offline attains the outcome floor."""
    check(rows,threshold)
    if mode not in ('online','offline'):
        raise ValueError('unknown mode')
    n=0
    ends=[]
    for row in rows:
        first=row[0][0]
        for j,(a,b) in enumerate(row):
            if j and (a if mode=='online' else b)-first>threshold:
                ends.append(n)
                first=a
            n+=1
        ends.append(n)
    return ends


def score(rows, ends, grace):
    """Return outcome tail measure, last-start tail measure and max start age."""
    check(rows,grace)
    it=iter(ends)
    n=last=loss=dispatch=max_age=0
    stop=next(it,None)
    for row in rows:
        for a,b in row:
            if last==n:
                start=a
            n+=1
            if stop==n:
                loss+=max(0,b-start-grace)
                dispatch+=max(0,a-start-grace)
                max_age=max(max_age,a-start)
                last=n
                stop=next(it,None)
        if last!=n:
            raise ValueError('omitted mandatory request cut')
    if stop is not None or last!=n:
        raise ValueError('invalid cut order')
    return loss,dispatch,max_age


def _priced(rows,L,price,age,sign):
    # Minimum cost for price per group, breaking ties to fewer (+1) or more (-1).
    ends=[]
    total=offset=0
    for row in rows:
        f=[0]; counts=[0]; pred=[0]
        cold=deque()
        hot=deque()
        p=0
        for j,(a,b) in enumerate(row):
            item=(f[j],counts[j],j)
            while cold and cold[-1]>=item:
                cold.pop()
            cold.append(item)
            while p<=j and row[p][0]<b-L:
                item=(f[p]-row[p][0],counts[p],p)
                while hot and hot[-1]>=item:
                    hot.pop()
                hot.append(item)
                p+=1
            while cold and cold[0][2]<p:
                cold.popleft()
            if age is not None:
                while cold and row[cold[0][2]][0]<a-age:
                    cold.popleft()
                while hot and row[hot[0][2]][0]<a-age:
                    hot.popleft()
            best=cold[0] if cold else None
            if hot:
                v,k,i=hot[0]
                candidate=(v+b-L,k,i)
                if best is None or candidate<best:
                    best=candidate
            v,k,i=best
            f.append(v+price)
            counts.append(k+sign)
            pred.append(i)
        i=len(row)
        rev=[]
        while i:
            rev.append(i+offset)
            i=pred[i]
        ends.extend(reversed(rev))
        total+=f[-1]
        offset+=len(row)
    return total,ends

def priced(rows,grace,price,age=None,prefer_many=False):
    check(rows,grace,age)
    if type(price) is not int or price<0:
        raise ValueError("invalid price")
    return _priced(rows,grace,price,age,-1 if prefer_many else 1)


def balance(few,many,target):
    """Sorted alternating cuts yield two more balanced optimal partitions."""
    if not len(few)<=target<=len(many):
        raise ValueError('outside bracket')
    while len(few)<target<len(many):
        c=list(merge(few,many))
        a,b=c[1::2],c[::2]
        if len(a)>=target:
            many=a
        else:
            few=b
    return few if len(few)==target else many


def fixed_budget(rows,grace,k,age=None):
    """Return optimum for exactly k checks, cuts, integer price and dual cost."""
    check(rows,grace,age)
    if type(k) is not int or k>sum(map(len,rows)) or k<(
        len(rows) if age is None else len(greedy(rows,age))):
        raise ValueError("infeasible check count")
    lo=-1
    hi=sum(row[-1][1]-row[0][0] for row in rows)+1
    while hi-lo>1:
        mid=(lo+hi)//2
        if len(_priced(rows,grace,mid,age,1)[1])<=k:
            hi=mid
        else:
            lo=mid
    dual,few=_priced(rows,grace,hi,age,1)
    other,many=_priced(rows,grace,hi,age,-1)
    if dual!=other:
        raise ArithmeticError("inconsistent penalized cost")
    cuts=balance(few,many,k)
    loss,_,peak=score(rows,cuts,grace)
    if (age is not None and peak>age) or loss!=dual-k*hi:
        raise ArithmeticError("certificate did not close")
    return loss,cuts,hi,dual
