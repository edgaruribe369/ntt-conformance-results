# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sensitivity analysis on the Horgan v2 baseline, with strictly modeled demand."""
from argparse import ArgumentParser
from csv import DictReader
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from demand_bounds import demand_summary, reserve


def demo(raw):
    raw = raw.replace(b'\r\n',b'\n')
    if sha256(raw).hexdigest() != 'f512eab1d7cac384c03cb29492061f2c40a942d8f1c7151299c07ea60a7b7b84':
        raise ValueError('expected Horgan et al. v2 baseline CSV')
    groups = {9:[],12:[],15:[]}
    for row in DictReader(StringIO(raw.decode('ascii'))):
        groups[int(float(row['VOA_dB']))].append(int(row['SecureKeyRate_bps'])//256)
    results = []
    for setting,series in groups.items():
        mean = sum(series)*95//(len(series)*100)
        for cap_pct in (100,105,110,125,150,200):
            blocks = [series[i:i+15] for i in range(0,len(series),15)]
            cap = mean*cap_pct//100
            values = [reserve(demand_summary(part,mean*len(part),cap,coarse)
                        for part in blocks) for coarse in [False,True]]
            results.append({'dB':setting,'nominal_per_slot':mean,'peak_pct':cap_pct,
                            'peak_per_slot':cap,'ordered_supply':values[0],'unordered_supply':values[1]})
    return results


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--csv',required=True,type=Path)
    print(json.dumps(demo(p.parse_args().csv.read_bytes()),indent=2))
