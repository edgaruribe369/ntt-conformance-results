"""Offline model of a nonpreemptive shared ClientHello/Finished serializer.

The unit of all inputs is an integer tick. Exact rate conversion is external.
Downlink is FIFO in the order of ClientHellos. Uplink is work conserving per
whole flight. Cross-flow preemption, loss, and transport feedback are absent.
"""
# SPDX-License-Identifier: MIT
from collections import deque


def complete(releases, hello, server, finish, transit=0, policy="finished"):
    """Return each client Finished receipt on an initially empty system.

    transit is the fixed one-way transit for every flight. On an exact ready
    tie the policy gives Finished priority, or FCFS with Finished first.
    """
    n = len(releases)
    assert len(hello) == len(server) == len(finish) == n and transit >= 0
    assert all(a<=b for a,b in zip(releases,releases[1:]))
    assert all(min(a,b,c)>0 for a,b,c in zip(hello,server,finish,strict=True))
    assert policy in ("finished","fifo")
    clock = releases[0] if n else 0
    down_departure = clock
    arrivals = deque()
    receipt = [None]*n
    i = 0
    while i<n or arrivals:
        readiness,j = arrivals[0] if arrivals else (None,None)
        launch = releases[i] if i<n else None
        if readiness is not None and readiness <= clock and (
            policy == "finished" or launch is None or launch > clock or readiness <= launch
        ):
            arrivals.popleft()
            clock += finish[j]
            receipt[j] = clock+transit
        elif launch is not None and launch <= clock:
            clock += hello[i]
            down_departure = max(down_departure,clock+transit)+server[i]
            arrivals.append((down_departure+transit,i))
            i += 1
        else:
            clock = min(x for x in (readiness,launch) if x is not None)
    return receipt
