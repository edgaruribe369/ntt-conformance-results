"""Replay measured TLS flight sizes on public Delft request clocks."""
# SPDX-License-Identifier: MIT
from argparse import ArgumentParser
from csv import DictReader
from dataclasses import asdict
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from json import dumps
from pathlib import Path
from zipfile import ZipFile

from reserved import Pipeline, minimum_uplink
from shared import simulate

DATA = Path(__file__).resolve().parent
ZIP_SHA = "381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba"
CLOCKS = {
    "sweep": ("160444_fidelity_vs_rate",10500,"6511b40d9505fc371e700aeae0932eb1f27b2989514a2889b59347f5d4e7ed32"),
    "tomography": ("172629_full_state_tomography",4500,"6973f8d5bc3d5a44689966450767508148ec3a2562f20bfb6724b58dbe028df1"),
}


def read_clock(raw,name):
    stem,count,digest = CLOCKS[name]
    with ZipFile(raw) as archive:
        csv = archive.read(f"charlie_data/20210930/20210930_{stem}_client_link_layer_request_timestamps.csv")
    if sha256(csv).hexdigest()!=digest:
        raise ValueError("incorrect component digest")
    ticks = [int(row["egp_create"]) for row in DictReader(StringIO(csv.decode("ascii")))]
    if len(ticks)!=count or any(a>=b for a,b in zip(ticks,ticks[1:])):
        raise ValueError("unexpected release clock")
    return [x-ticks[0] for x in ticks]


def flights(trust):
    counts = {}
    with (DATA/"flights.csv").open(newline="") as file:
        for row in DictReader(file):
            if row["trust"]==trust:
                count = tuple(int(row[k]) for k in ("client_hello","server_handshake","client_finished"))
                counts.setdefault(row["mode"],set()).add(count)
    full, = counts["full"]
    resumed, = counts["resumed"]
    decline, = counts["declined"]
    assert resumed[0]==decline[0] and full[2]==resumed[2]==decline[2]
    return full,resumed,decline


def pipeline(times,trust,force_full=False,transit=0):
    full,resumed,decline = flights(trust)
    last = -1_000_001
    offers = []
    for r in times:
        offer = not force_full and r-last<=1_000_000
        offers.append(offer)
        if not offer:
            last = r
    cases = [resumed if o else full for o in offers]
    a,b,c = zip(*cases,strict=True)
    return Pipeline(times,a,b,c,offers,decline[1]-resumed[1],transit)


def small_examples():
    r = [0,0,0]
    full,resumed,decline = flights("direct")

    def replay(names,u,d):
        modes = {"full":full,"resumed":resumed,"declined":decline}
        a,b,c = zip(*(modes[n] for n in names),strict=True)
        data = simulate(r,a,b,c,u,d)
        return dict(modes=names,uplink=u,downlink=d,scale=data.scale,
                    completed=data.completed,events=data.timeline,
                    worst=str(Fraction(data.worst_delay(r),data.scale)))

    rates = [replay(("full","full","resumed"),1200,x) for x in (8000,9000)]
    assert [Fraction(row["worst"]) for row in rates]==[31421,Fraction(95384,3)]
    branches = [replay(("full",mid,"full"),800,16000) for mid in ("resumed","declined")]
    assert [Fraction(row["worst"]) for row in branches]==[51798,50998]
    return dict(releases_us=r,rate_anomaly=rates,decline_anomaly=branches)


def measured_replay(path, clock, trust):
    if sha256(path.read_bytes()).hexdigest()!=ZIP_SHA:
        raise ValueError("incorrect Delft ZIP digest")
    t = read_clock(path,clock)
    slot = 50_000
    plan = pipeline(t,trust)
    full = pipeline(t,trust,force_full=True)
    results = []
    for down in (2500,4000,6000):
        for use,budget in ((plan,0),(plan,1),(plan,2),(full,0)):
            computed = minimum_uplink(use,down,budget,slot)
            row = dict(policy="offer" if use is plan else "full",downlink=down,budget=budget)
            if computed is not None:
                first,finish,w = computed
                b = set(w.declines)
                shared = simulate(use.release,use.hello,
                                  tuple(s+use.extra*(j in b) for j,s in enumerate(use.server)),
                                  use.finished,first+finish,down)
                row.update(dict(first=first,finish=finish,total_up=first+finish,witness=asdict(w),
                                shared_on_reserved_witness_us=str(
                                    Fraction(shared.worst_delay(t),shared.scale))))
            results.append(row)
    return dict(clock=clock,trust=trust,requests=len(t),offered=sum(plan.offers),
                deadline_us=slot,cases=results)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path,nargs="?")
    p.add_argument("clock",choices=CLOCKS,nargs="?",default="sweep")
    p.add_argument("trust",choices=("direct","chain"),nargs="?",default="direct")
    a=p.parse_args()
    print(dumps(measured_replay(a.archive,a.clock,a.trust) if a.archive
                else small_examples(),indent=2))
