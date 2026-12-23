# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Timing-only reader for Pompili et al., 4TU.ResearchData, doi:10.4121/16912522.

Usage: python3 -B link_trace.py link.zip [--download]
The 2021-09-30 client link-layer fidelity sweep was published under CC BY 4.0.
Times are integer microseconds on the source clock, not UTC. Original archive
and source tables remain under the terms of the source deposit. The loader
never executes the archived software or extracts files from the archive.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from typing import NamedTuple
from urllib.request import urlopen
from zipfile import ZipFile

URL = ('https://data.4tu.nl/file/8d660512-fc41-4a57-a375-a6ed4e97db7a/'
       'fcd8bf1e-e434-44c5-82d4-2197fde5b497')
SIZE = 75_747_879
SHA = '381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba'
PREFIX = 'charlie_data/20210930/20210930_160444_fidelity_vs_rate_client_link_layer_'
REQUESTS = PREFIX + 'request_timestamps.csv'
COMMANDS = PREFIX + 'ent_cmd_timestamps.csv'
HASHES = {
    REQUESTS: '6511b40d9505fc371e700aeae0932eb1f27b2989514a2889b59347f5d4e7ed32',
    COMMANDS: '302dd15413498a6711eb509caec1f8db09c05d4f35144d76e909fa56eac6e228',
}


class Request(NamedTuple):
    index: int
    run: int
    rep: int
    fid: int
    basis: str
    created: int
    ok: int
    commands: tuple[tuple[int, int], ...]


def checked(path, download=False):
    """Verify the original bytes before use or writing a new local copy."""
    target = Path(path)
    fetch = download and not target.exists()
    if fetch:
        with urlopen(URL, timeout=180) as stream:
            blob = stream.read(SIZE+1)
    else:
        blob = target.read_bytes()
    if len(blob) != SIZE or hashlib.sha256(blob).hexdigest() != SHA:
        raise ValueError('archive is not the expected Pompili et al. release')
    if fetch:
        with target.open('xb') as stream:
            stream.write(blob)
    return blob


def table(archive, name, header):
    raw = archive.read(name)
    if hashlib.sha256(raw).hexdigest() != HASHES[name]:
        raise ValueError('wrong source CSV')
    rows = csv.reader(io.StringIO(raw.decode('ascii')))
    if next(rows) != header.split(','):
        raise ValueError('column names')
    for i, row in enumerate(rows):
        if int(row[0]) != i:
            raise ValueError('nonconsecutive CSV index')
        yield row


def requests(path, download=False):
    """Return the 10,500 requests with their commands after all checks pass.

    Client EGP create and OK boundaries and ent_cmd and ent_outcome endpoints
    are integer microseconds. A command means an interface message and outcome.
    It does not count individual optical attempts. No other experiment is joined.
    """
    output = []
    count = last_request = last_command = 0
    with ZipFile(io.BytesIO(checked(path, download))) as z:
        req = table(z, REQUESTS, ',run,rep,fid,basis,egp_create,egp_ok')
        cmds = table(z, COMMANDS, ',ent_cmd,ent_outcome')
        row = next(cmds, None)
        for index, run, rep, fid, basis, begin, end in req:
            index, run, rep, fid, begin, end = map(int, (index, run, rep, fid, begin, end))
            if (run, rep, fid) != (index//420, (index//84)%5, 50+5*((index//12)%7)):
                raise ValueError('unexpected sweep ordering')
            if not last_request <= begin < end:
                raise ValueError('invalid request serial order')
            group = []
            while row is not None and int(row[1]) < end:
                left, right = int(row[1]), int(row[2])
                if not max(begin, last_command) <= left < right <= end:
                    raise ValueError('nonserial or uncontained command')
                group.append((left, right))
                count += 1
                last_command = right
                row = next(cmds, None)
            if not group:
                raise ValueError('request without a command')
            output.append(Request(index, run, rep, fid, basis, begin, end, tuple(group)))
            last_request = end
        if row is not None or count != 402_553 or len(output) != 10_500:
            raise ValueError('unmatched rows or unexpected count')
    return output


def summarize(rows):
    durations = [r.ok-r.created for r in rows]
    lengths = [b-a for r in rows for a,b in r.commands]
    gaps = [y-b for r in rows for (_,b),(y,_) in zip(r.commands, r.commands[1:])]
    prefix = sum(r.commands[0][0]-r.created for r in rows)
    suffix = sum(r.ok-r.commands[-1][1] for r in rows)
    if sum(lengths)+sum(gaps)+prefix+suffix != sum(durations):
        raise ValueError('elapsed time accounting')
    return dict(unit='microseconds', requests=len(rows), commands=len(lengths),
                commands_per_request_min_max=[min(len(r.commands) for r in rows),
                                              max(len(r.commands) for r in rows)],
                span=rows[-1].ok-rows[0].created, request_active=sum(durations),
                command_active=sum(lengths), internal_gaps=sum(gaps),
                before_first=prefix, after_last=suffix,
                request_min_max=[min(durations), max(durations)],
                command_min_max=[min(lengths), max(lengths)],
                internal_gap_min_max=[min(gaps), max(gaps)],
                requests_over_10s=sum(t>10_000_000 for t in durations),
                active_in_requests_over_10s=sum(t for t in durations if t>10_000_000),
                commands_over_10s=sum(t>10_000_000 for t in lengths),
                active_in_commands_over_10s=sum(t for t in lengths if t>10_000_000))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--download', action='store_true')
    args = parser.parse_args()
    print(json.dumps(summarize(requests(args.archive, args.download)), indent=2))
