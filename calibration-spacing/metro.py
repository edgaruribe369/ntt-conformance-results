# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Read the Stolk et al. 2024 4TU archive, doi:10.4121/983e4771-1d12-457f-a98e-fab3a2959288.v1."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

URL = ('https://data.4tu.nl/file/983e4771-1d12-457f-a98e-fab3a2959288/'
       'dd665392-2619-4aa0-ad9f-62f2f7d16b2c')
DIGEST = '65cb45f502b05e4934340fe95b5da4a673587d544731a60b70ac3bbb5a54a932'
SIZE = 35384410


def read(path, download=False):
    p = Path(path)
    get = download and not p.exists()
    if get:
        with urlopen(URL, timeout=150) as r:
            data = r.read(SIZE + 1)
    else:
        data = p.read_bytes()
    if len(data) != SIZE or sha256(data).hexdigest() != DIGEST:
        raise ValueError("expected exact bytes of Stolk et al. 4TU v1 archive")
    if get:
        with p.open('xb') as f:
            f.write(data)
    return data


def table(data, name):
    import h5py
    with ZipFile(BytesIO(data)) as z:
        raw = z.read('DataRepository/Figure2_FigureS7/' + name + '.h5')
    with h5py.File(BytesIO(raw), 'r') as f:
        return f[name][:]


def branches(data):
    """Seconds to centered propagation proxy, in half-picosecond ticks."""
    arr = table(data, 'OPNT')
    out = []
    # Two OPNT stream labels selected by the source Figure 2 notebook.
    for suffix, n in [(b'.1.18', 6340), (b'.2.18', 6818)]:
        rows = [(int(float(t)), int(v)) for t, name, v in arr[:, [0, 1, 11]]
                if name.endswith(suffix)]
        if (len(rows) != n or any(t % 1000 for t, _ in rows)
                or any(a[0] >= b[0] for a, b in zip(rows, rows[1:]))):
            raise ValueError("unrecognized OPNT rows")
        out.append({t // 1000: v - rows[0][1] for t, v in rows})
    return out
