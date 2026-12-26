"""Count DER field lengths for the pinned v3 fixtures without creating new certificates."""
# SPDX-License-Identifier: MIT
import argparse
import csv
import sys
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat
from chains import chains


def require(ok):
    if not ok:
        raise ValueError("Inconsistent fixture or DER field accounting")


def tlv(data, pos=0):
    """Return tag, offset of contents, end. Only single-octet tags occur here."""
    require(pos+2 <= len(data))
    tag, n = data[pos:pos+2]
    require((tag & 31) != 31)
    begin = pos + 2
    if n > 127:
        width = n - 128
        require(0 < width <= 4 and begin+width <= len(data) and data[begin] != 0)
        n = int.from_bytes(data[begin:begin+width], "big")
        require(n >= 128)
        begin += width
    require(begin + n <= len(data))
    return tag, begin, begin+n


def children(blob):
    tag, start, end = tlv(blob)
    require(tag == 48 and end == len(blob))
    while start < end:
        _, _, stop = tlv(blob, start)
        yield blob[start:stop]
        start = stop


def terms(cert):
    raw = cert.public_bytes(Encoding.DER)
    tbs, outer, bits = children(raw)
    require(tbs == cert.tbs_certificate_bytes)
    fields = list(children(tbs))
    # Explicit version, serial, signature, issuer, validity, subject, SPKI, extensions.
    require([f[0] for f in fields] == [160, 2, 48, 48, 48, 48, 48, 163])
    inner, spki = fields[2], fields[6]
    require(inner == outer)
    require(spki == cert.public_key().public_bytes(Encoding.DER, PublicFormat.SubjectPublicKeyInfo))
    tag, start, end = tlv(bits)
    require(tag == 3 and bits[start:end] == bytes([0]) + cert.signature)
    rest = sum(len(fields[i]) for i in (0, 1, 3, 4, 5, 7))
    cert_head = tlv(raw)[1]
    tbs_head = tlv(tbs)[1]
    require(len(tbs) == tbs_head + rest + len(inner) + len(spki))
    require(len(raw) == cert_head + len(tbs) + len(outer) + len(bits))
    return (len(raw), cert_head, tbs_head, len(spki), len(inner), len(outer), len(bits), rest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?")
    parser.add_argument("--terms", action="store_true")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if args.terms:
        writer.writerow("label role der cert_head tbs_head spki inner_alg outer_alg sig_bit_string rest".split())
    else:
        writer.writerow(["label", "leaf_rest", "issuer_rest"])
    for label, leaf, issuer in chains(args.folder):
        left, right = terms(leaf), terms(issuer)
        if args.terms:
            writer.writerow([label, "leaf", *left])
            writer.writerow([label, "issuer", *right])
        else:
            writer.writerow([label, left[-1], right[-1]])


if __name__ == "__main__":
    main()
