# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Check adjacent conflicts when the next request cannot shift."""
from pathlib import Path
import json
import sys
from gates import capped, schedule
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from link_trace import requests


def overlap(rows):
    checks = {
        'continuous': lambda g:schedule(g,20000,250,0),
        'near': lambda g:schedule(g,20000,250,249),
        'demand': lambda g:schedule(g,20000,250,250),
        'quiet': lambda g:capped(g,20000,250,20000)
    }
    result = {}
    for name, policy in checks.items():
        service = worker = 0
        for row, nxt in zip(rows,rows[1:]):
            g = [s-row.created for s,_ in row.commands] + [row.ok-row.created]
            p = policy(g)
            service += int(row.ok+p.extra > nxt.created)
            worker += int(row.created+p.last_issue+250 > nxt.created)
        result[name] = dict(release_overruns=service,worker_overruns=worker)
    return result


if __name__ == '__main__':
    print(json.dumps(overlap(requests(sys.argv[1])),indent=2))
