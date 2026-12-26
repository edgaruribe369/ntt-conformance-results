"""Offline fixed-priority return flight replay on a shared uplink."""
# SPDX-License-Identifier: MIT
from dataclasses import dataclass


@dataclass(frozen=True)
class Replay:
    scale: int
    completed: tuple
    timeline: tuple

    def worst_delay(self,releases):
        return max(t-r*self.scale for t,r in zip(self.completed,releases,strict=True))


def simulate(releases, phase1, phase2, phase3, uplink, downlink, *,
             outgoing_us=0, incoming_us=0, finish_first=True):
    """Nonpreemptive flights. Ties favor the supplied priority and index order."""
    if min(uplink,downlink)<=0 or min(outgoing_us,incoming_us)<0:
        raise ValueError("invalid reserved rate or propagation")
    n = len(releases)
    if n==0 or n!=len(phase1) or n!=len(phase2) or n!=len(phase3):
        raise ValueError("supply equal nonempty input sequences")
    if any(a>b for a,b in zip(releases,releases[1:])):
        raise ValueError("release times must be ordered")
    if any(x<=0 for values in (phase1,phase2,phase3) for x in values):
        raise ValueError("each flight must contain data")
    scale = uplink*downlink
    first_release = [r*scale for r in releases]
    to_server = outgoing_us*scale
    to_client = incoming_us*scale
    hello = done = 0
    available = []
    receipt = []
    log = []
    now = first_release[0]
    server_free = now
    while done<n:
        have_hello = hello<n and first_release[hello]<=now
        have_finished = done<len(available) and available[done]<=now
        if have_finished and (finish_first or not have_hello):
            end = now+8000*phase3[done]*downlink
            log.append(("finished",done,now,end))
            receipt.append(end+to_server)
            done += 1
            now = end
        elif have_hello:
            end = now+8000*phase1[hello]*downlink
            start_server = max(end+to_server,server_free)
            server_free = start_server+8000*phase2[hello]*uplink
            available.append(server_free+to_client)
            log.append(("hello",hello,now,end))
            log.append(("server",hello,start_server,server_free))
            hello += 1
            now = end
        else:
            next_arrival = []
            if hello<n:
                next_arrival.append(first_release[hello])
            if done<len(available):
                next_arrival.append(available[done])
            now = min(next_arrival)
    return Replay(scale,tuple(receipt),tuple(log))
