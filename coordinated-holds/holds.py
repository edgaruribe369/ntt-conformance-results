# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Match one token from every stream at common, separated start times."""


def match(windows,spacing,fifo=False):
    """Release-ordered integer intervals. Require ordered expiry unless FIFO is binding."""
    if not windows or type(spacing)!=int or spacing<0:
        raise ValueError('streams and a nonnegative integer spacing required')
    for stream in windows:
        if any(type(a)!=int or type(b)!=int or a>b for a,b in stream):
            raise ValueError('integer intervals required')
        for (a,b),(c,d) in zip(stream,stream[1:]):
            if a>c or (b>d and not fifo):
                raise ValueError('need ordered releases and expiries or explicit FIFO')
    if any(not line for line in windows):
        return []
    ptr=[0]*len(windows)
    out=[]
    t=max(line[0][0] for line in windows)
    while True:
        next_t=t
        for j,row in enumerate(windows):
            while ptr[j]<len(row) and row[ptr[j]][1]<t:
                ptr[j]+=1
            if ptr[j]==len(row):
                return out
            next_t=max(next_t,row[ptr[j]][0])
        if next_t>t:
            t=next_t
        else:
            out.append((t,tuple(ptr)))
            ptr=[v+1 for v in ptr]
            t+=spacing


def uniform(stamps,hold,duration,spacing,stop):
    """Fast count for increasing timestamps and fixed lifetime. All times integral."""
    if not stamps or any(type(x)!=int or x<0 for x in (hold,duration,spacing,stop)):
        raise ValueError('nonnegative integer parameters and nonempty stream set required')
    if hold<duration:
        return 0
    if any(not stream for stream in stamps):
        return 0
    if any(type(x)!=int or x<0 for stream in stamps for x in stream) or any(
            b<a for stream in stamps for a,b in zip(stream,stream[1:])):
        raise ValueError('nonnegative sorted integral timestamps required')
    pos=[0]*len(stamps)
    age=hold-duration
    end=stop-duration
    count=t=0
    while True:
        old=t
        for j,row in enumerate(stamps):
            i=pos[j]
            while i<len(row) and row[i]+age<t:
                i+=1
            if i==len(row):
                return count
            pos[j]=i
            t=max(t,row[i])
        if t>end:
            return count
        if old==t:
            count+=1
            t+=spacing
            for j in range(len(pos)):
                pos[j]+=1


def minimum(stamps,goal,duration,spacing,stop):
    if type(goal)!=int or goal<0:
        raise ValueError('nonnegative count required')
    if goal==0:
        return 0
    if uniform(stamps,stop,duration,spacing,stop)<goal:
        return None
    a,b=-1,stop
    while b-a>1:
        mid=(a+b)//2
        if uniform(stamps,mid,duration,spacing,stop)>=goal:
            b=mid
        else:
            a=mid
    return b
