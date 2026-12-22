"""Recount the two public loopback fixtures using Python and in-memory SQLite."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sqlite3


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def recount_proxy(path):
    """Split by hop, establish hook-specific IDs, then join by request key."""
    conn = sqlite3.connect(":memory:")
    conn.execute("""create table event (
        cohort text not null, hop text check (hop in ('front','back')),
        rid integer check (rid between 1 and 1000),
        socket integer check (socket between 1 and 100),
        grp text not null check (grp in ('H','X')),
        primary key(cohort,hop,rid))""")
    with path.open(newline="", encoding="utf-8") as src:
        fields = "schedule request front_socket front_group back_socket back_group".split()
        reader = csv.DictReader(src)
        check(reader.fieldnames == fields, "proxy CSV schema changed")
        for row in reader:
            check(None not in row, "extra CSV field")
            for hop in ("front", "back"):
                conn.execute("insert into event values (?,?,?,?,?)",
                             (row["schedule"], hop, int(row["request"]),
                              int(row[hop+"_socket"]), row[hop+"_group"]))

    # The same socket ordinal can occur in different runs and on both hops.
    conn.execute("""create view weights as
        select cohort, hop, socket, min(grp) as low, max(grp) as high,
               count(*) as weight
        from event group by cohort,hop,socket""")
    check(not conn.execute("select 1 from weights where low != high").fetchone(),
          "a socket carries different group labels")
    inventory = {}
    for cohort, hop, n, sockets, h, h_weight, x_weight in conn.execute("""
        select cohort,hop,sum(weight),count(*),sum(low='H'),
               sum(weight*(low='H')),sum(weight*(low='X'))
        from weights group by cohort,hop order by cohort,hop"""):
        check((n, sockets, h) == (1000,100,99), "incomplete or unexpected cohort")
        inventory[cohort,hop] = {"requests": n, "sockets": sockets,
            "hybrid_sockets": h, "hybrid_requests": h_weight, "classical_requests": x_weight}
    check(len(inventory)==8, "expected 4 schedules and 2 hops")
    proxy = {}
    for cohort, total, both, front, back, neither in conn.execute("""
        select f.cohort, count(*), sum(f.grp='H' and b.grp='H'),
            sum(f.grp='H' and b.grp='X'), sum(f.grp='X' and b.grp='H'),
            sum(f.grp='X' and b.grp='X')
        from event f join event b on f.cohort=b.cohort and f.rid=b.rid
        where f.hop='front' and b.hop='back' group by f.cohort"""):
        check(total==1000 and both+front+back+neither==total, "incomplete join")
        check(inventory[cohort,"front"]["hybrid_requests"] == both+front
              and inventory[cohort,"back"]["hybrid_requests"] == both+back,
              "weighted count inconsistent with joint table")
        proxy[cohort] = dict(front=inventory[cohort,"front"], back=inventory[cohort,"back"],
                             both=both, front_only=front, back_only=back, neither=neither,
                             meets_93pc=both*100 >= 93*total)
    expected = {"light":999, "aligned":950, "separated":900, "split":0}
    check({k:v["both"] for k,v in proxy.items()}==expected, "paper totals differ")
    check(all(proxy[k][h]["hybrid_requests"]==950 for k in ("aligned","separated")
              for h in ("front","back")), "marginal counts differ")

    # Counterfactual only. Reordering the second stream preserves every raw event.
    # Contrast its deliberately incorrect position match with the keyed join.
    controls = {}
    for cohort in ("aligned","separated"):
        a, b = [conn.execute("""select rid,grp from event where cohort=? and hop=?
                                order by rid""", (cohort,hop)).fetchall()
                for hop in ("front","back")]
        naive = []
        for offset in range(len(b)):
            reordered = b[offset:] + b[:offset]
            naive.append(sum(x[1]==y[1]=="H" for x,y in zip(a,reordered)))
            by_id = dict(reordered)
            check(sum(grp == by_id[rid] == "H" for rid,grp in a)==proxy[cohort]["both"],
                  "keyed result changed under reordering")
        controls[cohort] = {"keyed_both_all_rotations":proxy[cohort]["both"],
            "rotations":len(naive),"position_both_min":min(naive),"position_both_max":max(naive),
            "position_both_shift_50":naive[50],"position_meets_93pc":sum(x>=930 for x in naive)}
    conn.close()
    return proxy, controls


def recount_h2(path):
    windows = []
    trials = json.loads(path.read_text(encoding="utf-8"))["trials"]
    check(sorted(t["oldLoad"] for t in trials)==[10,90], "trial count")
    for trial in trials:
        check([r["phase"] for r in trial["windows"]]==["cutover","reuse","drained"],
              "window order")
        check(trial["accepted"]==2, "connection count")
        labels = {}
        for w in trial["windows"]:
            active = {r["id"]:r for r in w["active"]}
            check(len(active)==len(w["active"]), "duplicate active connection")
            for key,row in active.items():
                g = row["group"]
                check(g in ("X25519","X25519MLKEM768") and labels.setdefault(key,g)==g,
                      "unexpected group or conflicting labels")
                check(type(row["requests"]) is int and row["requests"]>0, "request count")
            fresh = w["opened"]
            check(len(set(fresh))==len(fresh) and set(fresh)<=set(active),"opened IDs")
            hybrid = {key for key,r in active.items() if r["group"]=="X25519MLKEM768"}
            response_count = sum(r["requests"] for r in active.values())
            covered = sum(active[k]["requests"] for k in hybrid)
            new_count = len(set(fresh)&hybrid)
            check(response_count==100 and len(hybrid)==1, "HTTP/2 counts")
            check((new_count,len(fresh))==((1,1) if w["phase"]=="cutover" else (0,0)),
                  "cutover observation")
            check((covered,len(active))==((100,1) if w["phase"]=="drained"
                                           else (100-trial["oldLoad"],2)), "traffic weights")
            windows.append(dict(old_load=trial["oldLoad"], phase=w["phase"],
                hybrid_new=[new_count,len(fresh)] if fresh else None,
                hybrid_active=[len(hybrid),len(active)],hybrid_requests=[covered,response_count]))
    return windows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proxy", type=Path, help="pool-study/observed.csv")
    parser.add_argument("h2", type=Path, help="h2-study/observed.json")
    args = parser.parse_args()
    joined, control = recount_proxy(args.proxy)
    print(json.dumps(dict(proxy_sha256=sha256(args.proxy.read_bytes()).hexdigest(),
          h2_sha256=sha256(args.h2.read_bytes()).hexdigest(),proxy=joined,
          rotation_control=control,h2=recount_h2(args.h2)),indent=2,sort_keys=True))
