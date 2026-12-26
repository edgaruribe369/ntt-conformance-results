"""Exact one-epoch signed delta menu selection. Units are bytes and clients."""
# SPDX-License-Identifier: MIT
from itertools import accumulate


def _prefix(weights,cache):
    n = max(0,sum(weights)-cache)
    return [min(n,w) for w in accumulate(weights,initial=0)]


def _terms(path,s,p):
    prev = 0
    ordinary = damage = 0
    for i,j in zip(path,path[1:]+(len(s),)):
        count = p[j]-p[i]
        ordinary += count*s[i]
        damage = max(damage,count*(s[i]-prev))
        prev = s[i]
    return ordinary,damage


def value(sizes,weights,full,path,cache,price,fail=True):
    """Net savings versus sending one full object per client."""
    s = [full-x for x in sizes]
    saved,loss = _terms(tuple(path),s,_prefix(weights,cache))
    return saved-price*sum(sizes[i] for i in path)-(loss if fail else 0)


def _limited(s,p,charge,k,cap):
    # A state (h,i) has paid for every selected variant through i but
    # credited only clients strictly before i. h = -1 is the full fallback.
    n = len(s)
    states = {i:[(-1,-charge[i],(i,None))] for i in range(n)}
    answer = 0,()
    for length in range(1,k+1):
        new = {}
        # For fixed i, as next index j decreases, allowed predecessors
        # expand from the right. Lists in states were built in index order.
        for i,preds in states.items():
            best = None
            pos = len(preds)-1
            for j in range(n,i,-1):
                weight = p[j]-p[i]
                while pos>=0:
                    h,v,path = preds[pos]
                    if (s[i]-(s[h] if h>=0 else 0))*weight>cap:
                        break
                    if best is None or v>best[0]:
                        best = (v,path)
                    pos -= 1
                if best is None:
                    continue
                score = best[0]+s[i]*weight
                if j==n:
                    if score>answer[0]:
                        answer = score,best[1]
                elif length<k:
                    new.setdefault(j,[]).append((i,score-charge[j],(j,best[1])))
        states = dict(sorted(new.items()))
        if not states:
            break
    score,node = answer
    rev = []
    while node:
        index,node = node
        rev.append(index)
    return score,tuple(reversed(rev))


def optimize(sizes,weights,full,k,cache,price,fail=True):
    """Return optimal nonnegative net savings and zero-based selected indices.

    The supplied order must be increasing by base number, nonincreasing
    by object bytes. No suppression of equal byte sizes or empty cohorts.
    """
    if len(weights)!=len(sizes) or any(type(x) is not int for x in
            (*weights,*sizes,full,k,cache,price)):
        raise ValueError("use integer sizes, counts, prices and budgets")
    if min(k,cache,price,*weights)<0 or full<=0 or any(not 0<x<full for x in sizes):
        raise ValueError("invalid prices, weights, budgets or byte lengths")
    if any(x<y for x,y in zip(sizes,sizes[1:])):
        raise ValueError("delta byte sizes must be nonincreasing")
    p = _prefix(weights,cache)
    s = [full-x for x in sizes]
    charge = [price*x for x in sizes]
    answer = (0,())
    cap = p[-1]*full
    while True:
        ordinary,path = _limited(s,p,charge,min(k,len(s)),cap)
        if not fail:
            return ordinary,path
        if ordinary<=answer[0]:
            return answer
        _,loss = _terms(path,s,p)
        if ordinary-loss>answer[0]:
            answer = ordinary-loss,path
        if loss==0:
            return answer
        cap = loss-1
