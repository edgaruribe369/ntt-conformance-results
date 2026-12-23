# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Public measurements of Pompili et al., doi:10.4121/16912522.v1 (CC BY 4.0)."""
import csv
from hashlib import sha256
from io import BytesIO, TextIOWrapper
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

URL = ('https://data.4tu.nl/file/8d660512-fc41-4a57-a375-a6ed4e97db7a/'
       'fcd8bf1e-e434-44c5-82d4-2197fde5b497')
HASH = '381c5e0fbefe5533401f19945b6eab2e3026625baa1d82a4ca777753986971ba'


def archive(path, download=False):
    target = Path(path)
    new = download and not target.exists()
    if new:
        with urlopen(URL, timeout=180) as f:
            payload = f.read(75_747_880)
    else:
        payload = target.read_bytes()
    if sha256(payload).hexdigest() != HASH:
        raise ValueError("archive digest mismatch")
    if new:
        with target.open('xb') as f:
            f.write(payload)
    return ZipFile(BytesIO(payload))


def rows(z, experiment):
    suffix = experiment+'_client_link_layer_request_timestamps.csv'
    fn, = [f for f in z.namelist() if f.endswith(suffix)]
    with TextIOWrapper(z.open(fn), encoding='ascii') as stream:
        records = list(csv.DictReader(stream))
    expected = {'fidelity_vs_rate':10500, 'full_state_tomography':4500}[experiment]
    last = 0
    if len(records)!=expected:
        raise ValueError("wrong request count")
    for k,r in enumerate(records):
        s,e = int(r['egp_create']),int(r['egp_ok'])
        if int(r[''])!=k or not last<=s<e:
            raise ValueError("record sequence")
        last = e
    return records


def spans(z, experiment):
    return [(int(r['egp_create']),int(r['egp_ok'])) for r in rows(z,experiment)]
