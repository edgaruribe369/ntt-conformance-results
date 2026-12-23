# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent closed-form regression for larger budgets in allpairs.cpp.

The prior block family has 5 eligible positions per 12 ticks. Theorem on
the sharp threshold in When Disruption Limits Interact gives cost 2s+1 to
exclude 4m-s events for 0 <= s < m. Its compatible constructions use the
extreme endpoints for every smaller budget. Here scores count events.
"""
from pathlib import Path
import json
from compare import encode, batch


def check():
    tests,expected = [],[]
    for m in range(1,51):
        t = [j*12+a for j in range(m) for a in (0,1,3,5,7)]
        data = [1]*len(t),[1]*len(t),1,1
        tests.append(encode(t,data,1,2,2,5,12))
        expected.append([4*m-min(m,(b+1)//2) for b in range(13)])
    outputs = batch(Path(__file__).with_name('allpairs'),tests)
    if outputs!=expected:
        raise ArithmeticError('prior-family profile')
    return dict(calendars=len(outputs),budgets=13,checked_scores=len(outputs)*13)


if __name__=='__main__':
    print(json.dumps(check(),indent=2))
