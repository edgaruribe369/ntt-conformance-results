"""Audit dashboard labels for a fixed cohort of resumed sessions. Edgar Uribe."""
import argparse
import csv
import json
import sys
from dataclasses import dataclass, replace
from pathlib import Path

# This study classifies only two share identifiers. Never guess the rest.
LABEL = {29: "classical", 4588: "hybrid"}


@dataclass(frozen=True)
class Session:
    identity: str
    dashboard: str
    observed: str | None


def value(row):
    number = row.get("current_share")
    if number is None:
        return None
    if type(number) is not int or not 0 <= number <= 65535:
        raise ValueError("current_share must be an unsigned 16-bit integer or null")
    return LABEL.get(number)


def load(path, lab=False):
    rows = []
    with Path(path).open(encoding="utf-8") as source:
        for line, text in enumerate(source, 1):
            row = json.loads(text)
            if not isinstance(row, dict):
                raise ValueError(f"line {line} is not a record")
            rows.append(row)
    if lab:
        return pairs(rows)
    return [Session(r["id"], r["dashboard"], value(r)) for r in rows]


def pairs(rows):
    """Use the *measured* first share to simulate a dashboard that carries it forward."""
    grouped = {}
    for r in rows:
        key = tuple(r[k] for k in ("client", "server", "first", "second", "pair"))
        slot = r["slot"]
        if type(slot) is not int or slot not in (1, 2) or r["resumed"] is not (slot == 2):
            raise ValueError("expected an initial session then one resumption")
        slots = grouped.setdefault(key, {})
        if slot in slots:
            raise ValueError("duplicate slot for a lab pair")
        slots[slot] = value(r)
    sessions = []
    for key, slots in grouped.items():
        if set(slots) != {1, 2} or slots[1] is None:
            raise ValueError("need both records and a known initial share to simulate the dashboard")
        sessions.append(Session(json.dumps(key), slots[1], slots[2]))
    return sessions


def summary(sessions, scenario="observed"):
    n = len(sessions)
    if not n:
        raise ValueError("empty cohort")
    seen = set()
    claimed = hybrid = unknown = over = under = 0
    for s in sessions:
        if not isinstance(s.identity, str) or not s.identity.strip() or s.identity in seen:
            raise ValueError("each resumed session must have a distinct nonempty string id")
        seen.add(s.identity)
        if s.dashboard not in LABEL.values() or s.observed not in (*LABEL.values(), None):
            raise ValueError("unexpected label")
        positive = s.dashboard == "hybrid"
        claimed += positive
        if s.observed is None:
            unknown += 1
            continue
        actual = s.observed == "hybrid"
        hybrid += actual
        over += positive and not actual
        under += actual and not positive

    def pct(k):
        return f"{100 * k / n:.6f}"

    errors = over + under
    return dict(scenario=scenario, n=n, dashboard_h=claimed, current_h=hybrid,
                unknown=unknown, known_over=over, known_under=under,
                dashboard_pct=pct(claimed), hybrid_min_pct=pct(hybrid),
                hybrid_max_pct=pct(hybrid + unknown),
                net_pp=pct(claimed - hybrid) if not unknown else "",
                net_min_pp=pct(claimed - hybrid - unknown),
                net_max_pp=pct(claimed - hybrid),
                mismatch_pct=pct(errors) if not unknown else "",
                mismatch_min_pct=pct(errors), mismatch_max_pct=pct(errors + unknown))


def scenarios(sessions):
    if any(s.observed is None for s in sessions):
        raise ValueError("controlled masks require fully classified input")
    yield summary(sessions, "complete")
    for name, hide in (
        ("hide_new_hybrid", lambda s: s.observed == "hybrid" and s.dashboard == "classical"),
        ("hide_new_classical", lambda s: s.observed == "classical" and s.dashboard == "hybrid"),
        ("hide_changes", lambda s: s.observed != s.dashboard),
        ("hide_all", lambda s: True),
    ):
        yield summary([replace(s, observed=None) if hide(s) else s for s in sessions], name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="one JSON object per line")
    parser.add_argument("--lab", action="store_true", help="pair the original lab observations")
    parser.add_argument("--scenarios", action="store_true", help="simulate selective loss on complete data")
    args = parser.parse_args()
    try:
        sessions = load(args.input, args.lab)
        rows = list(scenarios(sessions)) if args.scenarios else [summary(sessions)]
    except (KeyError, OSError, TypeError, ValueError) as error:
        parser.error(str(error))
    out = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    out.writeheader()
    out.writerows(rows)


if __name__ == "__main__":
    main()
