"""Choose round 1.5 Mbit/s first lanes and least integer downlinks before return."""
# SPDX-License-Identifier: MIT
import json
import sys
from hashlib import sha256
from pathlib import Path

from three_lanes import measured_ready

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from study import CLOCKS, ZIP_SHA, pipeline, read_clock


def fit(model, budget, down):
    ready, scale = measured_ready(model.release, model.hello, model.server,
                                  model.offers, budget, model.extra, 1500, down)
    # Strict, to leave positive time for the third leg.
    return all(w.time < (r+50000)*scale for w,r in zip(ready,model.release,strict=True))


def scenario(model, budget):
    lo,hi = 0,1000000
    assert fit(model,budget,hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if fit(model,budget,mid):
            hi = mid
        else:
            lo = mid
    return dict(budget=budget,uplink_kbps=1500,downlink_kbps=hi,
                total_kbps=1500+hi,all_full=not any(model.offers))


if __name__=="__main__":
    archive = Path(sys.argv[1])
    if sha256(archive.read_bytes()).hexdigest()!=ZIP_SHA:
        raise ValueError("incorrect archive")
    report = {}
    for name in CLOCKS:
        t = read_clock(archive,name)
        for trust in ("direct","chain"):
            report[name+"-"+trust] = [
                scenario(pipeline(t,trust,full),k)
                for full,k in ((False,0),(False,1),(False,2),(True,0))]
    print(json.dumps(report,indent=2))
