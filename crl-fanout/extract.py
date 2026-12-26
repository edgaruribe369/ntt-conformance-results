"""Extract calendar counts from three frozen public CRL fixtures. No network."""
# SPDX-License-Identifier: MIT
from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys
from cryptography import x509

DATA = {
    'thawte':('thawte.crl','e14a0ae21d9592cf1511f7edabcef9827d6566de5bde8e0b1a2279ee86388a27'),
    'incommon':('z1.crl','2e38abd004d07b0570835029afdcba59d8082704d49fd6c7203acd89814927a7'),
    'symantec':('z2.crl','3e706e58bf7b999dede539a8dd0538f0dcd8a3c7d8903dcae50f177e14380d7b')
}


def schedule(folder, name):
    filename,digest = DATA[name]
    raw = (Path(folder)/filename).read_bytes()
    if sha256(raw).hexdigest()!=digest:
        raise ValueError("input digest mismatch")
    crl = x509.load_der_x509_crl(raw)
    today = crl.last_update_utc.date()
    age = [(today-entry.revocation_date_utc.date()).days for entry in crl]
    assert min(age)>=0
    counts = Counter(max(120,256-a) for a in age if a<180)
    print(name,today,len(crl),sum(counts.values()),file=sys.stderr)
    return counts


if __name__=="__main__":
    counts=schedule(*sys.argv[1:])
    print("number,new_revocations")
    for n in range(120,257):
        print(n,counts[n],sep=",")
