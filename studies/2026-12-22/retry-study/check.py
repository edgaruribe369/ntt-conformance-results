"""A policy for terminal test events. Python 3.10+, no dependencies. Edgar Uribe."""
from collections import defaultdict

PLAN = {"alpha": "left", "beta": "left", "gamma": "right", "delta": "right"}
RUN = "demo-1"
KEYS = {"run", "shard", "case", "attempt", "outcome"}


def classify(events, plan=PLAN, permitted_skips=frozenset({"gamma"}), run=RUN):
    """Trust the caller's plan. Each required test has exactly one named shard."""
    histories = defaultdict(dict)
    for row in events:
        if not isinstance(row, dict) or set(row) != KEYS:
            return "BLOCK"
        name, attempt, result = row["case"], row["attempt"], row["outcome"]
        if not isinstance(name, str) or name not in plan or row["shard"] != plan[name]:
            return "BLOCK"
        if row["run"] != run or type(attempt) is not int or attempt not in (1, 2):
            return "BLOCK"
        if result not in ("PASS", "FAIL", "SKIP") or attempt in histories[name]:
            return "BLOCK"
        histories[name][attempt] = result
    if set(histories) != set(plan) or not plan:
        return "BLOCK"
    recovered = False
    for name, attempts in histories.items():
        if attempts == {1: "PASS"} or (name in permitted_skips and attempts == {1: "SKIP"}):
            continue
        if attempts != {1: "FAIL", 2: "PASS"}:
            return "BLOCK"
        recovered = True
    return "RECOVERED" if recovered else "CLEAN"
