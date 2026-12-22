"""Edgar Uribe. Offline check of the paired HTTPS observations."""
from collections import Counter
from copy import deepcopy
import json
from pathlib import Path
import sys

X, H = "X25519", "X25519MLKEM768"
BLOCK = [(X, X), (X, H), (H, X), (H, H)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def audit(data):
    rows = data["rows"]
    require(len(rows) == 32, "request count")
    require(data["accepted"] == {"front": 32, "back": 32}, "connection counts")
    for index, item in enumerate(rows):
        require(type(item["id"]) is int and item["id"] == index + 1, "request order")
        require((item["front"], item["back"]) == BLOCK[index % 4], "unexpected group pair")
        for field in ("frontCipher", "backCipher"):
            require(item[field] in {"TLS_AES_128_GCM_SHA256", "TLS_AES_256_GCM_SHA384",
                                    "TLS_CHACHA20_POLY1305_SHA256"}, "unexpected cipher")
    grid = Counter((r["front"], r["back"]) for r in rows)
    require(grid == Counter({key: 8 for key in BLOCK}), "unbalanced matrix")
    return {
        "requests": len(rows),
        "connections": sum(data["accepted"].values()),
        "front_only_hybrid": grid[H, X],
        "back_only_hybrid": grid[X, H],
        "both_hybrid": grid[H, H],
        "neither_hybrid": grid[X, X],
        "different_group": sum(r["front"] != r["back"] for r in rows),
        "same_cipher": sum(r["frontCipher"] == r["backCipher"] for r in rows),
    }


def check_controls(source):
    for change in ("missing", "repeated", "substituted", "unknown", "count"):
        sample = deepcopy(source)
        rows = sample["rows"]
        if change == "missing":
            rows.pop()
        elif change == "repeated":
            rows[-1] = rows[-2]
        elif change == "substituted":
            rows[1]["back"] = rows[1]["front"]
        elif change == "unknown":
            rows[0]["back"] = None
        else:
            sample["accepted"]["back"] -= 1
        try:
            audit(sample)
        except ValueError:
            continue
        raise AssertionError("Accepted altered record: " + change)


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("observed.json")
    records = json.loads(path.read_bytes())
    summary = audit(records)
    check_controls(records)
    print(json.dumps(summary, indent=2))
