# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Counterfactual periodic policy refresh on unchanged serialized timelines."""
from itertools import product
from sys import argv
import json
from link_trace import requests


def intervals(created,closed,free,age,delay):
    if not (0<delay<=age//2 and created<closed):
        raise ValueError('invalid delay or duration')
    t=max(created,free)
    while t<closed:
        yield t+delay,t+age
        t+=age-delay


def check():
    count=0
    for age in range(2,13):
        for d in range(1,age//2+1):
            for r,ok,free in product(range(3),range(3,20),range(7)):
                slots=list(intervals(r,ok,free,age,d))
                if any(b!=c or a>c-d for (a,b),(c,_) in zip(slots,slots[1:])):
                    raise ArithmeticError('overlap or gap')
                for t in range(r,ok):
                    covered=any(a<=t<=b for a,b in slots)
                    if covered!=(t>=max(r,free)+d):
                        raise ArithmeticError('coverage')
                    count+=1
    return count


def replay(rows,age,delay):
    free=count=missed=requests_late=total=0
    for row in rows:
        windows=list(intervals(row.created,row.ok,free,age,delay))
        if windows:
            free=windows[-1][0]
        count+=len(windows)
        if not windows or row.commands[0][0]<windows[0][0]:
            requests_late+=1
        j=0
        for t,_ in row.commands:
            while j<len(windows) and windows[j][1]<t:
                j+=1
            if j==len(windows) or windows[j][0]>t:
                missed+=1
            elif not delay<=t-(windows[j][0]-delay)<=age:
                raise ArithmeticError('invalid observation time')
            total+=1
    return dict(age_us=age,delay_us=delay,checks_launched=count,starts=total,
                requests_late=requests_late,starts_uncovered=missed)


if __name__=='__main__':
    rows=requests(argv[1])
    print(json.dumps(dict(cells=check(),cases=[replay(rows,20000,d)
                     for d in [250,500,1000,2000,5000,10000]]),indent=2))
