# SPDX-License-Identifier: MIT
"""Verify aggregate schedules from three historical test fixtures with openssl crl.

Run with the source directory and the project inputs directory as arguments.
The default compares all 137 rows in each CSV. This does not authenticate the
historic issuer, verify the original signature or query any distribution point.
"""
from collections import Counter
from datetime import datetime
from hashlib import sha256
from pathlib import Path
import csv
import locale
import os
import subprocess
import sys

# filename, reporting label, update date (UTC), pinned byte digest
FIXTURES = [
    ("thawte.crl","thawte","2007-11-27",
     "e14a0ae21d9592cf1511f7edabcef9827d6566de5bde8e0b1a2279ee86388a27"),
    ("z1.crl","incommon","2018-08-20",
     "2e38abd004d07b0570835029afdcba59d8082704d49fd6c7203acd89814927a7"),
    ("z2.crl","symantec","2018-07-31",
     "3e706e58bf7b999dede539a8dd0538f0dcd8a3c7d8903dcae50f177e14380d7b"),
]


def parse_time(data):
    return datetime.strptime(data, "%b %d %H:%M:%S %Y GMT")


def summarize(source, expected_date, digest):
    raw = source.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("wrong source digest: "+source.name)
    output = subprocess.run(["openssl","crl","-inform","DER","-noout","-text"],
                            input=raw, stdout=subprocess.PIPE, check=True,
                            env=dict(os.environ,LC_ALL="C")).stdout
    fields = [line.strip().partition(": ") for line in output.decode("ascii").splitlines()]
    current, = (parse_time(v) for k,_,v in fields if k=="Last Update")
    assert current.date().isoformat()==expected_date
    dates = [parse_time(v) for k,_,v in fields if k=="Revocation Date"]
    assert len(dates)==sum(k=="Serial Number" for k,_,v in fields)>0
    assert max(dates)<=current
    counts = Counter((current.date()-d.date()).days for d in dates)
    # Number 120 pools the oldest 44 retained dates. Number 256 is day zero.
    retained = sum(counts[a] for a in range(180))
    baseline = sum(counts[a] for a in range(136,180))
    values = [baseline]+[counts[a] for a in range(135,-1,-1)]
    assert len(values)==137 and sum(values)==retained
    print(source.name, "dates",len(dates),"retained",retained,"baseline",baseline,
          "excluded",len(dates)-retained, "day zero",values[-1])
    return [(str(n),str(v)) for n,v in enumerate(values,start=120)]


def main(directory,inputs):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    locale.setlocale(locale.LC_TIME,"C")
    for file,name,date,signature in FIXTURES:
        expected = summarize(directory/file,date,signature)
        with (inputs/(name+".csv")).open(newline="",encoding="ascii") as stream:
            rows = csv.reader(stream)
            assert next(rows)==["number","new_revocations"]
            assert [tuple(row) for row in rows]==expected,name
    print("411 aggregate rows matched")


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
