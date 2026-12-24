# SPDX-License-Identifier: MIT
"""Use dates of actual attached public release assets, with modeled constraints."""
import json,datetime
from planner import min_peak,plan
from collections import Counter

def sample():
    data=json.load(open("data/releases.json"))
    # Fixed calendar, same 176 days for all available release samples.
    first=datetime.date.fromisoformat("2026-07-01")
    end=datetime.date.fromisoformat("2026-12-23")
    events=[]
    for name,rs in data.items():
        for r in rs:
            if not r["stable"]: continue
            for s in r["asset_days"]:
                date=datetime.date.fromisoformat(s)
                if first<=date<=end:
                    events.append(((date-first).days,name))
    return sorted(events),(end-first).days+1

def make(events,lwin,swin):
    # The class indicates a hypothetical policy, not an observed TSA request.
    return [(d,d+(lwin if "openssl" in name or "git-for-windows" in name else swin),
             int("openssl" in name or "git-for-windows" in name)) for d,name in events]

def replay():
    events,T=sample()
    print(Counter(name for _,name in events))
    print('strictDepth flexibleDepth strictSlack flexibleSlack strictPeak flexPeak splitPeak jointPeak individualPeak')
    for a,b in ((1,4),(1,16),(2,4),(4,4)):
        for lw,sw in ((0,0),(0,3),(1,7),(3,1),(3,7),(7,7)):
            j=make(events,lw,sw)
            t=T+max(lw,sw)
            m1=min_peak([p for p in j if p[2]],t,b,a)
            m2=min_peak([p for p in j if not p[2]],t,b,a)
            m=min_peak(j,t,b,a)
            solo=min_peak(j,t,1,1)
            assert m<=m1+m2 and m<=solo
            out=plan(j,[m]*t,b,a)
            assert out is not None
            assert sum(len(g) for time in out for tok in time for g in tok)==len(j)
            print(a.bit_length()-1,(a*b).bit_length()-1,lw,sw,m1,m2,m1+m2,m,solo)
if __name__=="__main__":replay()
