"""Recheck Finished reservations on public Delft release clocks."""
# SPDX-License-Identifier: MIT
import json
import sys
from pathlib import Path
from fractions import Fraction

from three_lanes import ceil_ratio, final_bound, measured_ready, minimum_finished_rate

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE))
from study import read_clock, pipeline, ZIP_SHA
from hashlib import sha256


def source_case(clock, trust, archive):
    releases = read_clock(archive,clock)
    cases = json.loads((BASE/"headroom-inputs.json").read_text())[f"{clock}-{trust}"]
    response = []
    for prior in cases:
        all_full = prior["all_full"]
        budget = prior["budget"]
        prior_u, prior_d = prior["uplink_kbps"], prior["downlink_kbps"]
        workload = pipeline(releases,trust,force_full=all_full)
        c,s,f,flags,extra = (workload.hello,workload.server,workload.finished,
                             workload.offers,workload.extra)
        sizing = []
        for percent in (100, 101, 105, 110, 120):
            u = ceil_ratio(prior_u * percent, 100)
            d = ceil_ratio(prior_d * percent, 100)
            ready, scale = measured_ready(releases, c, s, flags, budget, extra, u, d)
            deadlines = [(r + 50_000) * scale for r in releases]
            reserve = minimum_finished_rate([r.time for r in ready], deadlines, f, scale)
            assert reserve is not None
            at_reserve = final_bound(releases, c, s, f, flags, budget, extra, u, d, reserve.rate)
            assert at_reserve.delay_numerator <= at_reserve.scale * 50_000
            if reserve.rate > 1:
                before = final_bound(releases, c, s, f, flags, budget, extra, u, d, reserve.rate - 1)
                assert before.delay_numerator > before.scale * 50_000
            sizing.append({
                "first_kbps": u, "down_kbps": d, "finished_kbps": reserve.rate,
                "total_kbps": u + d + reserve.rate,
                "first_two_headroom_pct": percent - 100,
                "critical_finished_span": [reserve.first, reserve.last],
                "prior_max_lag_exact_us": str(Fraction(
                    max(r.time - t * scale for r, t in zip(ready, releases, strict=True)),
                    scale
                )),
            })
        response.append({
            "mode": "full" if all_full else "offers", "budget": budget,
            "prior_two_stage_rate_kbps": prior["total_kbps"], "sizing": sizing,
        })
    return {"clock": clock, "trust": trust, "cases": response}


def main():
    if len(sys.argv) != 2:
        raise SystemExit("supply path to the original Delft archive")
    archive = Path(sys.argv[1])
    if sha256(archive.read_bytes()).hexdigest()!=ZIP_SHA:
        raise ValueError("Delft archive digest mismatch")
    print(json.dumps([
        source_case(clock, trust, archive)
        for clock in ("sweep", "tomography")
        for trust in ("direct", "chain")
    ], indent=2))


if __name__ == "__main__":
    main()
