# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Construct weekly transition tables from a local pinned OPSD derivative."""
from collections import Counter
from datetime import date, timedelta
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import csv
import io

DATA_SHA = "729b025d984497827cb6b89048d7c2c6a551e7aa727bc47ea0b74a2d1e84675d"
SOURCE = "https://github.com/jenfly/opsd/blob/e62374961f90a1accced6d2bbca5afe7f9e05045/opsd_germany_daily.csv"


def read(source):
    data = Path(source).read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != DATA_SHA:
        raise ValueError("Use the pinned data file")
    rows = {}
    for row in csv.DictReader(io.StringIO(data.decode("ascii"))):
        day = date.fromisoformat(row["Date"])
        if day in rows:
            raise ValueError("Duplicate day")
        rows[day] = None
        if row["Wind+Solar"] and row["Consumption"]:
            a, b = Decimal(row["Wind+Solar"]), Decimal(row["Consumption"])
            if not (a.is_finite() and b.is_finite() and a >= 0 and b > 0):
                raise ValueError("Invalid daily measure")
            rows[day] = (a, b)
    return rows


def cohorts(rows, step, first=0):
    if type(step) is not int or not 1 <= step <= 100 or first not in range(7):
        raise ValueError("Check bin and day of week")
    start, end = date(2012,1,1), date(2017,12,31)
    start += timedelta(days=(first-start.weekday()) % 7)
    groups, skipped = [], 0
    while start + timedelta(days=6) <= end:
        week = [rows.get(start + timedelta(days=i)) for i in range(7)]
        start += timedelta(days=7)
        if None in week:
            skipped += 1
            continue
        groups.append(tuple(int((100*a)//(step*b)) for a,b in week))
    return groups, skipped


def transitions(groups):
    return [[[a,b,count] for (a,b), count in sorted(Counter(
                 (row[i], row[i+1]) for row in groups).items())]
            for i in range(len(groups[0])-1)]
