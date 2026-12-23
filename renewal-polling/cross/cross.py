# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Integrate fixed-grid Certbot decisions against the ordinary Boulder timing model."""
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
from fractions import Fraction as F
from io import BytesIO
import json
from pathlib import Path
import sys
from types import SimpleNamespace as NS

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "certbot"))
from replay import Clock, Config, REV, extract, require

BOULDER = "68d322b22ccc1a65fc4a1a1bf7e60ec19c109e57"
HOUR = 3600
STEP = 6 * HOUR
ISSUED = datetime(2026, 1, 1, tzinfo=timezone.utc)
HEADERS = range(4 * STEP // 5, 6 * STEP // 5)


def fixture(hours):
    """Translate the ordinary window calculation for these whole-second endpoints."""
    lifetime = hours * HOUR
    expiry = ISSUED + timedelta(seconds=lifetime - 1)
    offset, rem = divmod(lifetime, 2 if hours < 10 * 24 else 3)
    require(not rem and lifetime % 100 == 0)
    center = expiry - timedelta(seconds=offset)
    margin = timedelta(seconds=lifetime // 100)
    return (NS(not_valid_before_utc=ISSUED, not_valid_after_utc=expiry),
            NS(start=center - margin, end=center + margin))


def unexpected(*args, **kwargs):
    raise RuntimeError("Unexpected branch")


def visit(env, cert, window, now, prior, retry_seconds, midpoint):
    """One source-level replay, starting with one persisted retry timestamp or none."""
    Clock.instant = now
    config = Config()
    if prior is not None:
        config["acme_renewal_info"] = {"ari_retry_after": prior}
    lineage = NS(server="fixture", configfile=config, configuration={},
                 version=lambda *a: "mock", latest_common_version=lambda: 1,
                 autorenewal_is_enabled=lambda: True, ocsp_revoked=lambda _: False)
    draws = []

    def draw(a, b):
        require(a == 0 and b == (window.end - window.start).total_seconds())
        require(a < midpoint < b)
        draws.append(midpoint)
        return float(midpoint)

    response = NS(headers={"Retry-After": str(retry_seconds)},
                  json=lambda: NS(suggested_window=window))
    env.update(datetime=NS(datetime=Clock, timedelta=timedelta, timezone=timezone),
               configobj=NS(ConfigObj=dict), storage=NS(atomic_rewrite=lambda _, d: config.update(d)),
               open=lambda *a: BytesIO(b"mock"), logger=NS(debug=lambda *a: None, warning=unexpected),
               random=NS(uniform=draw), x509=NS(load_pem_x509_certificate=lambda _: cert),
               messages=NS(RenewalInfo=NS(from_json=lambda obj: obj)),
               _renewal_info_path_component=lambda _: "mock")
    c = env["ClientV2"]()
    c.directory = {"renewalInfo": "fixture"}
    c.net = NS(get=lambda *a, **kw: response)
    yes = env["should_autorenew"](lineage, {"fixture": c})
    stamp = config["acme_renewal_info"]["ari_retry_after"]
    require(config == {"acme_renewal_info": {"ari_retry_after": stamp}})
    require(len(draws) <= 1)
    if draws:
        require(datetime.fromisoformat(stamp) == now.replace(tzinfo=None)
                + timedelta(seconds=retry_seconds))
    else:
        require(stamp == prior)
    return yes, bool(draws), stamp


def count_classes(env):
    """Check every possible integer header on a 90-day fixture before grouping."""
    cert, window = fixture(90 * 24)
    counts = Counter()
    for h in HEADERS:
        yes, drew, stamp = visit(env, cert, window, window.start, None, h, 1)
        require(drew and not yes)
        # Probe each offset independently with the same stored state.
        for j in (1, 2):
            now = window.start + timedelta(seconds=j * STEP)
            yes, drew, _ = visit(env, cert, window, now, stamp, STEP, 1)
            require(drew == (h <= j * STEP) and yes == drew)
            if j == 1:
                counts[STEP if drew else STEP + 1] += 1
    return counts


def integrate(env, hours, counts):
    cert, w = fixture(hours)
    width = int((w.end - w.start).total_seconds())
    cuts = list(range(0, width, STEP)) + [width]
    bins = [(F(a + b, 2), F(b - a, width)) for a, b in zip(cuts, cuts[1:])]
    remaining = {None: F(1)}
    rows, evaluations = [], 0
    mean, fallback = F(), F()
    for tick in range(0, width + 2 * STEP, STEP):
        if not remaining:
            break
        now = w.start + timedelta(seconds=tick)
        next_mass = defaultdict(F)
        ari, default = F(), F()
        for stamp, mass in remaining.items():
            for x, px in bins:
                for header, count in counts.items():
                    positive, drew, new = visit(env, cert, w, now, stamp, header, x)
                    evaluations += 1
                    # Hidden choices on a suppressed visit all lead to the same result.
                    weight = mass * px * F(count, len(HEADERS))
                    if not positive:
                        next_mass[new] += weight
                    elif drew:
                        ari += weight
                    else:
                        default += weight
        require(sum(next_mass.values()) + ari + default == sum(remaining.values()))
        rows.append({"hour": tick // HOUR, "via_ari": str(ari), "via_default": str(default)})
        mean += (ari + default) * F(tick, HOUR)
        fallback += default
        remaining = next_mass
    require(not remaining)
    return {"lifetime_hours": hours, "width_seconds": width, "midpoint_bins": len(bins),
            "calendar_evaluations": evaluations, "mean_hour": str(mean),
            "fallback_probability": str(fallback), "visits": rows}


def main(root):
    env = extract(root)
    counts = count_classes(env)
    require(counts == {STEP: 4321, STEP + 1: 4319})
    runs = [integrate(env, h, counts) for h in (160, 45 * 24, 64 * 24, 90 * 24)]
    print(json.dumps({"certbot": REV, "boulder_model": BOULDER,
                      "scope": "controlled visits, ideal uniform jitter, no observed fleet",
                      "header_probes": 3 * len(HEADERS),
                      "next_visit_eligible": counts[STEP], "next_visit_skipped": counts[STEP + 1],
                      "runs": runs}, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
