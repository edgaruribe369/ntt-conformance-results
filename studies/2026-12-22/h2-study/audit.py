"""Verify the two local migration trials. Edgar Uribe, MIT."""
import copy
import csv
import json
from pathlib import Path
import sys

X, H = "X25519", "X25519MLKEM768"


def require(condition):
    if not condition:
        raise ValueError("Report disagrees with trial design")


def ratio(n, d):
    return "undefined" if not d else f"{n}/{d}"


def audit(data):
    trials = data["trials"]
    require([t["oldLoad"] for t in trials] == [90, 10])
    rows = []
    for trial in trials:
        windows = trial["windows"]
        require(trial["accepted"] == 2)
        require([w["phase"] for w in windows] == ["cutover", "reuse", "drained"])
        for i, w in enumerate(windows):
            old = trial["oldLoad"] if i < 2 else 0
            expected = {2: (H, 100-old)}
            if old:
                expected[1] = (X, old)
            sessions = w["active"]
            require(len(sessions) == len(expected))
            require({s["id"]: (s["group"], s["requests"]) for s in sessions} == expected)
            require(w["opened"] == ([2] if i == 0 else []))
            new = [s for s in sessions if s["id"] in w["opened"]]
            rows.append([trial["oldLoad"], w["phase"],
                         ratio(sum(s["group"] == H for s in new), len(new)),
                         ratio(sum(s["group"] == H for s in sessions), len(sessions)),
                         ratio(sum(s["requests"] for s in sessions if s["group"] == H),
                               sum(s["requests"] for s in sessions))])
    return rows


def controls(data):
    for change in ("extra_handshake", "missing_window", "unmapped", "count", "duplicate"):
        d = copy.deepcopy(data)
        windows = d["trials"][0]["windows"]
        if change == "extra_handshake":
            windows[1]["opened"] = [2]
        elif change == "missing_window":
            windows.pop()
        elif change == "unmapped":
            windows[0]["active"][1]["group"] = None
        elif change == "count":
            windows[1]["active"][0]["requests"] += 1
        else:
            windows[2]["active"].append(windows[2]["active"][0])
        try:
            audit(d)
        except ValueError:
            continue
        raise RuntimeError("Missed control " + change)


if __name__ == "__main__":
    p = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("observed.json")
    data = json.loads(p.read_text())
    result = audit(data)
    controls(data)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["old_requests_at_cutover","window","hybrid_new","hybrid_active","hybrid_requests"])
    writer.writerows(result)
