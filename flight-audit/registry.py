# SPDX-License-Identifier: MIT
"""Read the pinned CISA CSV locally. Emit only the length histogram."""
import hashlib, csv, sys, io
from collections import Counter
from pathlib import Path

revision='5317b45cf28b4d3727f705910264526316f9cfe4'
digest='2c260192caac7bc5f191875d8d225beeb0734d3e70106aafc07a99bb299e605b'
def read(source):
    raw=Path(source).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=digest:
        raise ValueError('Expected cisagov/dotgov-data at '+revision)
    names=[r['Domain name'].lower() for r in csv.DictReader(io.StringIO(raw.decode('utf8'),newline=''))]
    if not (len(names)==len(set(names))==17301 and all(s.isascii() and s.endswith('.gov') for s in names)):
        raise ValueError('Unexpected registry data')
    return Counter(map(len,names))

if __name__=='__main__':
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['length','count'])
    w.writerows(sorted(read(sys.argv[1]).items()))
