"""Offline audit of request-level labels for the four schedules. Edgar Uribe."""
from collections import defaultdict, Counter
import csv
from pathlib import Path
import sys

N = 1000
SCHEDULES = {"light":(999,999), "aligned":(950,950),
             "separated":(950,900), "split":(500,0)}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def analyze(data):
    cases = defaultdict(list)
    for row in data:
        cases[row["schedule"]].append(row)
    require(set(cases)==set(SCHEDULES), "missing or unexpected schedule")
    for scenario,(marginal,joint) in SCHEDULES.items():
        rows = cases[scenario]
        require(Counter(int(r["request"]) for r in rows)==Counter(range(1,N+1)), "request set")
        for hop in ("front","back"):
            socks = defaultdict(set)
            for r in rows:
                socks[int(r[hop+"_socket"])].add(r[hop+"_group"])
            require(set(socks)==set(range(1,101)), "socket inventory")
            require(Counter(tuple(sorted(v)) for v in socks.values())=={("X",):1,("H",):99},
                    "group changed or unexpected connection mix")
            require(sum(r[hop+"_group"]=="H" for r in rows)==marginal, "unexpected hop count")
        count = sum(r["front_group"]==r["back_group"]=="H" for r in rows)
        require(count==joint, "unexpected joint coverage")
        yield [scenario,N,99,99,marginal,marginal,count, max(0,2*marginal-N),
               marginal, "PASS" if count>=930 else "BELOW"]


if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("observed.csv")
    with path.open(newline="") as f:
        data=list(csv.DictReader(f))
    rows=list(analyze(data))
    for damaged in [data[1:],data[:-1]+[data[0]], [dict(data[0],front_group="X")]+data[1:],
                    [dict(data[0],back_socket=101)]+data[1:]]:
        try:
            list(analyze(damaged))
        except ValueError:
            continue
        raise AssertionError("control not detected")
    out=csv.writer(sys.stdout,lineterminator="\n")
    out.writerow("schedule requests front_h_of_100 back_h_of_100 front_h_requests back_h_requests both_h_requests lower upper threshold_93pct".split())
    out.writerows(rows)
