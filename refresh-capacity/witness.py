# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Find a violated interval at the previous integer rate for a fixed plan."""
from pathlib import Path
from sys import argv
import json
from pace import place, earliest_expiry, valid
from link_trace import requests
from field import read


def bottleneck(t, full, resumed, plan, deadline, threshold):
    r = threshold - 1
    start = length = best = 0
    for j, release in enumerate(t):
        if r * (release - t[start]) >= 8000 * length:
            start, length = j, 0
        length += full if plan[j] else resumed
        span = release + deadline - t[start]
        excess = length * 8000 - r * span
        if excess > best:
            best = excess
            result = dict(first=start + 1, last=j + 1, full=sum(plan[start:j+1]),
                          bytes=length, window_us=span)
    if best <= 0:
        raise ArithmeticError("plan fits at the lower rate")
    return result


def report(path):
    rows = requests(path)
    t = [x.created - rows[0].created for x in rows]
    folder = Path(__file__).parent
    full, resume = read(folder / 'handshake.csv')['pqauth']
    case = json.loads((folder / 'tradeoff.json').read_text())
    a, d = case['age_us'], case['deadline_us']
    plans = {}
    for key in ('expiry','rate_with_minimum_count','minimum_rate'):
        rate = case[key]
        plan = earliest_expiry(t,a) if key == 'expiry' else place(t,a,d,full,resume,rate)
        if not plan or not valid(t,a,d,full,resume,rate,plan):
            raise ArithmeticError('invalid comparison')
        plans[key] = plan
    out = {}
    for key, plan in plans.items():
        z = bottleneck(t,full,resume,plan,d,case[key])
        z['full_in_same_window'] = {k:sum(p[z['first']-1:z['last']]) for k,p in plans.items()}
        out[key] = z
    return out


if __name__ == '__main__':
    print(json.dumps(report(argv[1]),indent=2))
