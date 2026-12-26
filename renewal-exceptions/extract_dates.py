# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Extract validity bounds from a local copy of the May 2026 CT regression fixture."""

import base64
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

from cryptography import x509
from cryptography.x509.oid import ExtendedKeyUsageOID


PIN = "a8b23fd68eee37e487d441c82b5602e6997eaa4df942556fa00fe3bc181124ca"


def extract(source):
    contents = Path(source).read_bytes()
    if sha256(contents).hexdigest() != PIN:
        raise ValueError("unexpected CT fixture digest")
    seen = set()
    dates = []
    excluded = 0
    for snapshot in json.loads(contents):
        # RFC 6962 section 3.4. Header, timestamp, then LogEntryType.
        leaf = base64.b64decode(snapshot["leaf_input"], validate=True)
        if leaf[:2] != b"\x00\x00":
            raise ValueError("expected v1 timestamped entry")
        kind = int.from_bytes(leaf[10:12], "big")
        if kind == 1:
            excluded += 1
            continue
        if kind != 0:
            raise ValueError("unknown CT log entry type")
        size = int.from_bytes(leaf[12:15], "big")
        der = leaf[15:15 + size]
        ref = json.loads(snapshot["expected_full"])["data"]["leaf_cert"]
        fingerprint = sha256(der).hexdigest()
        if fingerprint != ref["sha256"].replace(":", "").lower():
            raise ValueError("unexpected certificate fingerprint")
        if fingerprint in seen:
            continue
        seen.add(fingerprint)
        cert = x509.load_der_x509_certificate(der)
        lookup = cert.extensions.get_extension_for_class
        if lookup(x509.BasicConstraints).value.ca:
            raise ValueError("CA certificate")
        if ExtendedKeyUsageOID.SERVER_AUTH not in lookup(x509.ExtendedKeyUsage).value:
            raise ValueError("expected server authentication usage")
        start = int(cert.not_valid_before_utc.timestamp())
        end = int(cert.not_valid_after_utc.timestamp())
        if (start, end) != (ref["not_before"], ref["not_after"]):
            raise ValueError("fixture date disagrees with certificate")
        dates.append((start, end))
    if (len(dates), excluded, len(set(dates))) != (26, 14, 14):
        raise ValueError("unexpected fixture populations")
    return sorted(dates)


if __name__ == "__main__":
    rows = extract(sys.argv[1])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["not_before", "not_after"])
    writer.writerows(rows)
