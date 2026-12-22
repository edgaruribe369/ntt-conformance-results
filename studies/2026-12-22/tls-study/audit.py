"""Audit this fixed two-run study independently from the socket driver."""
from collections import Counter, defaultdict
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
GO = ("go1.26.12", "go1.27.5")
NODE = "Node.js v24.24.0 / OpenSSL 3.5.10"
X, H = "X25519", "X25519MLKEM768"
REGISTRY = {29: X, 4588: H}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def audit(rows):
    expected = {(server, client, a, b, pair, slot)
                for server in GO for client in (server, NODE) for a in (X,H)
                for b in (X,H) for pair in range(1,17) for slot in (1,2)}
    order = ("server","client","first","second","pair","slot")
    counts = Counter()
    for r in rows:
        key = tuple(r[k] for k in order)
        require(key in expected, "duplicate or unplanned cell")
        expected.remove(key)
        require(r["version"] == "TLSv1.3" and r["verified"] is True and
                r["echo"] is True and r["cipher"] == "TLS_AES_128_GCM_SHA256", "session")
        resumed = r["slot"] == 2
        require(r["resumed"] is resumed and r["selected_psk"] is resumed, "resumption")
        actual = REGISTRY[r["current_share"]]
        target = r["second" if resumed else "first"]
        require(actual == r["server_group"] == r["client_group"] == target, "share mismatch")
        if resumed:
            counts[(r["first"], actual)] += 1
    require(not expected, "missing observation")
    return counts


def projection(rows, fields):
    bins = defaultdict(Counter)
    for row in rows:
        bins[tuple(row[f] for f in fields)][row["current_share"]] += 1
    mixed = [c for c in bins.values() if len(c)>1]
    return (len(bins), len(mixed), sum(sum(c.values()) for c in mixed),
            sum(min(c.values()) for c in mixed))


def report():
    for filename in ["observed.jsonl","repeated.jsonl"]:
        rows = [json.loads(line) for line in (HERE/filename).read_text().splitlines()]
        counts = audit(rows)
        resumed = [r for r in rows if r["resumed"]]
        print(filename, len(rows), "total", len(resumed), "resumed")
        for (a,b), n in sorted(counts.items()):
            print(a, "->", b, n)
        print("Carry-forward errors", sum(v for (a,b),v in counts.items() if a != b))
        print("View | bins | mixed bins | rows in mixed bins | minimum forced errors")
        base = ("version","cipher","server","client")
        for fields in [base, base+("first",), base+("client_group",), base+("server_group",)]:
            print(" + ".join(fields), *projection(resumed, fields), sep=" | ")


if __name__ == "__main__":
    report()
