# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Shared parser for Jiri Weiss's archived normalized railway rates."""
from datetime import datetime
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

DOI = "https://doi.org/10.5281/zenodo.15873852"
SCALE = 10**9
SHA256 = {"COW":"88ed99fac6122cc52b6d35c9b91e1d73e2cc1cd9996175c80b7eb824dbfc0dac",
          "T12":"d8befbb1f489204a870be8e8aeb8aca3203d422d0f86f0a63870c70a84e567b8"}


def observations(folder, label, hold):
    data=(Path(folder)/("data_"+label+".txt")).read_bytes()
    if sha256(data).hexdigest()!=SHA256[label] or hold not in ("earlier","later"):
        raise ValueError("original Zenodo file and rate hold required")
    stamps=[]
    rates=[]
    for line in data.decode("ascii").splitlines():
        a,b=line.split()
        t=datetime.fromisoformat(a).timestamp()
        r=Decimal(b)*SCALE
        if t!=int(t) or (stamps and stamps[-1]>=t) or r<0 or r!=int(r):
            raise ValueError("unexpected data")
        stamps.append(int(t))
        rates.append(int(r))
    delta=[b-a for a,b in zip(stamps,stamps[1:])]
    rates=rates[:-1] if hold=="earlier" else rates[1:]
    return stamps,delta,[v*t for v,t in zip(rates,delta)]
