"""Information lost by summarizing a planned two-shard test job. Edgar Uribe."""
from collections import Counter, defaultdict
from itertools import product, combinations
from pathlib import Path
import csv
import json
import subprocess
import sys
from check import classify

HERE = Path(__file__).resolve().parent
FIELDS = ("run","shard","case","attempt","outcome")
KINDS = ("pass","skip","fail","recover","missing","orphan","stale","moved","duplicate")


def slot(i, kind):
    name = ("alpha","beta","gamma","delta")[i]
    shard = "left" if i<2 else "right"
    e = dict(run="demo-1",shard=shard,case=name,attempt=1,outcome="PASS")
    return {"pass":[e], "skip":[dict(e,outcome="SKIP")], "fail":[dict(e,outcome="FAIL")],
            "recover":[dict(e,outcome="FAIL"),dict(e,attempt=2)], "missing":[],
            "orphan":[dict(e,attempt=2)], "stale":[dict(e,run="demo-0")],
            "moved":[dict(e,shard="right" if i<2 else "left")], "duplicate":[e,e]}[kind]


def grid():
    # The generation oracle uses scenario names, never the evaluator or its plan.
    for modes in product(KINDS,repeat=4):
        ok = all(m in ("pass","recover") or i==2 and m=="skip" for i,m in enumerate(modes))
        label = ("RECOVERED" if "recover" in modes else "CLEAN") if ok else "BLOCK"
        yield [e for i,m in enumerate(modes) for e in slot(i,m)], label


def paired(corpus):
    # Valid histories and controls have identical event counts and outcomes.
    # Only the first event's run label changes.
    for rows, label in corpus:
        if label!="BLOCK":
            yield rows, label
            yield [dict(rows[0],run="other"), *rows[1:]], "BLOCK"


def project(events, view):
    if view == "final":
        # Highest numbered attempt per case, independent of event arrival order.
        names = sorted({e["case"] for e in events})
        return tuple((n,max((e["attempt"],e["outcome"]) for e in events if e["case"]==n)[1])
                     for n in names)
    return tuple(sorted(tuple(e[k] for k in view) for e in events))


def counts(corpus, view):
    bins = defaultdict(Counter)
    for events,label in corpus:
        bins[project(events,view)][label] += 1
    binary = [min(c["BLOCK"],c["CLEAN"]+c["RECOVERED"]) for c in bins.values()]
    return (len(bins),sum(x>0 for x in binary),sum(sum(c.values()) for c in bins.values()
            if c["BLOCK"] and c["CLEAN"]+c["RECOVERED"]),sum(binary),
            sum(sum(c.values())-max(c.values()) for c in bins.values()))


def verify(corpus):
    for events,expected in corpus:
        for order in (events, list(reversed(events))):
            if classify(order) != expected:
                raise ValueError((events,expected,classify(order)))
    return Counter(label for _,label in corpus)


def demo():
    folder = HERE/"unittest-demo"
    plan = dict(test_join="left",test_trim="left",test_casefold="right",test_label="right")
    finals = []
    for flags,expected in [([], "RECOVERED"), (["--clean"], "CLEAN")]:
        raw = subprocess.check_output([sys.executable,"-B",folder/"run_demo.py",*flags])
        events = [json.loads(line) for line in raw.splitlines()]
        if classify(events,plan,set())!=expected:
            raise ValueError("wrong demo outcome")
        finals.append(project(events,"final"))
    if finals[0]!=finals[1]:
        raise ValueError("the two terminal views should coincide")


def main():
    corpus = list(grid())
    examples = json.loads((HERE/"holdout"/"cases.json").read_text())
    demo()
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["corpus","rows","clean","recovered","blocked","fields","groups",
                     "mixed_groups","ambiguous_rows","binary_error_floor","three_class_error_floor"])
    for name,data in [("grid",corpus),("paired",list(paired(corpus))),
                      ("holdout",[(x["events"],x["expected"]) for x in examples])]:
        labels = verify(data)
        prefix = (name,len(data),labels["CLEAN"],labels["RECOVERED"],labels["BLOCK"])
        writer.writerow([*prefix, "final",*counts(data,"final")])
        for k in range(6):
            for subset in combinations(FIELDS,k):
                # Even zero fields preserve multiplicity, i.e., total row count.
                writer.writerow([*prefix, "+".join(subset) or "event_count", *counts(data,subset)])


if __name__ == "__main__":
    main()
