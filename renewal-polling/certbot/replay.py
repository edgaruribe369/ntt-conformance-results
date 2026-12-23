# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Offline timing replay using functions extracted from two verified Certbot files."""
from __future__ import annotations

import ast
import datetime as dt
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from types import SimpleNamespace as NS


REV = "0e514e5a839af00c4cf54b0e9bb49a72f6ba339c"
CLIENT = "acme/src/acme/client.py"
RENEW = "certbot/src/certbot/_internal/renewal.py"
DIGESTS = {
    CLIENT: "13177bdea1e3addfa133a61d44dec775a7c158c4bda918fbc8992372d26f8c7c",
    RENEW: "71acfb11c06285656ede38a37e7c8b2dc719eb7507cad15dc202e29e7b6a54c0",
}
START = dt.datetime(2026, 1, 1, tzinfo=dt.timezone.utc)
STEP = dt.timedelta(hours=6)
SLOTS = 12
WINDOW = NS(start=START, end=START + SLOTS * STEP)


def require(ok):
    if not ok:
        raise ValueError("Unexpected input, replay state, or decision")


def extract(root):
    """Load only the named routine bodies, local imports and module setup excluded."""
    modules = {}
    for path, expected in DIGESTS.items():
        data = (root / path).read_bytes()
        if sha256(data).hexdigest() != expected:
            raise ValueError("Expected unmodified Certbot v5.12.1 file " + path)
        modules[path] = ast.parse(data, filename=path)
    cls, = (n for n in modules[CLIENT].body
            if isinstance(n, ast.ClassDef) and n.name == "ClientV2")
    cls.body = [n for n in cls.body if isinstance(n, ast.FunctionDef)
                and n.name in {"renewal_time", "retry_after"}]
    routines = [n for n in modules[RENEW].body if isinstance(n, ast.FunctionDef)
                and n.name in {"_ari_renewal_time", "_default_renewal_time", "should_autorenew"}]
    key, = (n for n in modules[RENEW].body if isinstance(n, ast.Assign)
            and getattr(n.targets[0], "id", "") == "ARI_RETRY_AFTER_CONFIG_ITEM")
    require(len(cls.body) == 2 and len(routines) == 3)
    # The compiler inherits postponed annotations so type-only imports are unnecessary.
    env = {}
    for path, nodes in ((CLIENT, [cls]), (RENEW, [key, *routines])):
        exec(compile(ast.Module(body=nodes, type_ignores=[]), path, "exec"), env)
    return env


class Clock(dt.datetime):
    @classmethod
    def now(cls, tz=None):
        return cls.instant.replace(tzinfo=None) if tz is None else cls.instant.astimezone(tz)


class Config(dict):
    filename = "memory"


def branch(env, state, i, offset, retry_steps, default_at):
    """One visit on a fresh, in-memory lineage with specified persistent state."""
    Clock.instant = START + i * STEP
    default_time = START + dt.timedelta(hours=default_at)
    cert = NS(not_valid_before_utc=default_time - dt.timedelta(days=60),
              not_valid_after_utc=default_time + dt.timedelta(days=30))
    cfg = Config(state)
    lineage = NS(server="issuer", configfile=cfg, configuration={},
                 version=lambda *a: "memory", latest_common_version=lambda: 1,
                 autorenewal_is_enabled=lambda: True, ocsp_revoked=lambda _: False)
    seen = []

    def uniform(lo, hi):
        require(lo == 0 and hi == SLOTS * STEP.total_seconds() and lo <= offset <= hi)
        seen.append(offset)
        return offset

    def fail(*args, **kwargs):
        raise RuntimeError("Unexpected upstream exception path")

    response = NS(headers={"Retry-After": str(int(retry_steps * STEP.total_seconds()))},
                  json=lambda: NS(suggested_window=WINDOW))
    env.update(datetime=NS(datetime=Clock, timedelta=dt.timedelta, timezone=dt.timezone),
               random=NS(uniform=uniform), x509=NS(load_pem_x509_certificate=lambda _: cert),
               _renewal_info_path_component=lambda _: "fixture",
               messages=NS(RenewalInfo=NS(from_json=lambda body: body)),
               configobj=NS(ConfigObj=dict), storage=NS(atomic_rewrite=lambda _, v: cfg.update(v)),
               open=lambda *a: BytesIO(b"fixture"),
               logger=NS(debug=lambda *a: None, warning=fail))
    client = env["ClientV2"]()
    client.directory = {"renewalInfo": "memory"}
    client.net = NS(get=lambda *a, **kw: response)
    decision = env["should_autorenew"](lineage, {"issuer": client})
    require(len(seen) <= 1)
    return decision, cfg, len(seen)


def run(env, retry_steps, default_at):
    """Enumerate all 12 possible draws at each reachable state, including skipped visits."""
    survival = Fraction(1)
    state = {}
    rows = []
    for i in range(SLOTS + 1):
        if not survival:
            break
        branches = [branch(env, state, i, (j + 0.5) * STEP.total_seconds(),
                           retry_steps, default_at) for j in range(SLOTS)]
        cfg, draws = branches[0][1:]
        require(all((c, n) == (cfg, draws) for _, c, n in branches))
        require(draws == int(i % retry_steps == 0))
        if draws:
            retry = (START + (i + retry_steps) * STEP).replace(tzinfo=None).isoformat()
            require(cfg == {"acme_renewal_info": {"ari_retry_after": retry}})
        else:
            require(cfg == state)
        wins = sum(d for d, _, _ in branches)
        require(wins == (i if draws else SLOTS * int(i * 6 > default_at)))
        mass = survival * Fraction(wins, SLOTS)
        rows.append({"hour": i * 6, "draws_per_visit": draws, "positive_branches": wins,
                     "first_positive_mass": str(mass)})
        state, survival = cfg, survival - mass
    require(survival == 0)
    mean = sum(Fraction(row["first_positive_mass"]) * row["hour"] for row in rows)
    return {"retry_hours": retry_steps * 6, "default_threshold_hour": default_at,
            "branches_evaluated": len(rows) * SLOTS, "mean_first_positive_hour": str(mean),
            "visits": rows}


def main(root):
    env = extract(root)
    # An exact tie on a successful response is not a positive decision.
    for i in range(SLOTS + 1):
        decision, _, calls = branch(env, {}, i, i * STEP.total_seconds(), 1, 960)
        require(not decision and calls == 1)
    runs = [run(env, retry, threshold) for retry, threshold in ((1, 960), (2, 960), (2, 9))]
    print(json.dumps({"project": "certbot/certbot", "revision": REV, "sha256": DIGESTS,
                      "scope": "offline routine replay, simulated clock and ARI replies",
                      "tie_checks": SLOTS + 1, "runs": runs}, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
