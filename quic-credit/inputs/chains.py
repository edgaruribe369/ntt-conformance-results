"""Offline pairing of the 12 Amazon Trust Services demonstration fixtures."""
# SPDX-License-Identifier: MIT
from pathlib import Path
import csv
import hashlib
import sys
from cryptography import x509
from cryptography.hazmat.primitives.serialization import Encoding

REVISION = '65b61256cecb2c8252bdc847dd383814f17fae0f'
DIGESTS = {
    'e2m02.cer': 'f9693255933b68159d168aa9a247da1dc66e23c0620338ef7149e48f83b1ae79',
    'e2m03.cer': '493e78eee8cca1f26e6494ed924985af3fa9e6110eaa61c3214e8d73b4047316',
    'e3m02.cer': 'a7d15e62c78825919fb59bde58efcfb0225b4107dfc60026885420185dc69b63',
    'e3m03.cer': 'f40da455be136e0db31a116ffd3c3002b1ebbc591558493fe630a9c8c9afad70',
    'expired.rootca1.demo.amazontrust.com.cer': 'c799dafce7d30e80b8a765e2e1f8743034345cc0ef73758e2611e9917bbf17de',
    'expired.rootca2.demo.amazontrust.com.cer': '342dc1faf478bd368b1c24d310919f372444aee1379340e47d45a30bc757f31e',
    'expired.rootca3.demo.amazontrust.com.cer': '439169122c0a6856f982c4682a269a80edd16d8c84418983da8f400b807d25de',
    'expired.rootca4.demo.amazontrust.com.cer': 'f71b61218ff1797f31c9880794cda05c98c3d1a7fd8f3f95dbd0ce26c6fb60e5',
    'r2m02.cer': 'b0f330a31a0c50987e1c3a7bb02c2dda682991d3165b517bd44fba4a6020bd94',
    'r2m03.cer': 'bf8a69027bcc8d2d42a6e6d25bdd4873f6a34b8f90edf07e86c5d6916da0b933',
    'r4m01.cer': '40fe28dc925d1a8a6b8f861863eb57cd30c6776416ab8a99920bac7c925a4174',
    'r4m02.cer': '2cc39f6789b967b0282aeaca4548f602a1b274e90d260773e9e7b0f7c0f13432',
    'revoked.rootca1.demo.amazontrust.com.cer': '85dc7b05561d6e14f5bf879ef34d028614e9f9531ed4f44432e3145dfe6a7870',
    'revoked.rootca2.demo.amazontrust.com.cer': '84da4705a921fb54f6cb7f2bf7d598da73c4ef000572afc2b38c3e294de97a63',
    'revoked.rootca3.demo.amazontrust.com.cer': 'adb2a56016a501c118da8d913d256425db08e7b847d9d03bd62d68e2ca75b38d',
    'revoked.rootca4.demo.amazontrust.com.cer': '0030c4f358e2a109f2a6f6793bc3a8f36d11fcafb81f54c698cc82eb990204dc',
    'valid.rootca1.demo.amazontrust.com.cer': '6a434267814ef4966139b6e9fdb31490c2b614ad18612e263a75c4eae39273b7',
    'valid.rootca2.demo.amazontrust.com.cer': '297ff8b2af18da061a8607b8378e75b2304629b4bfff5f8f14c3d803d35a8ce4',
    'valid.rootca3.demo.amazontrust.com.cer': '78828b25c76d9f2e4aea9d42484702e4e3be97133d4d28493f493e68c9a195c5',
    'valid.rootca4.demo.amazontrust.com.cer': 'e08da5e94f5c95b4134d86010581afaa69c29812d187dfb4b0db23cf76f6eafb',
}


def chains(folder=None):
    """Return (label, leaf, issuer) triples. Validate leaf signatures, not trust."""
    folder = Path(folder) if folder is not None else Path(__file__).resolve().parent / "sources"
    result = []
    files = {}
    for name, expected in DIGESTS.items():
        data = (folder / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"{name} digest differs from pinned source")
        cert = x509.load_der_x509_certificate(data)
        if cert.public_bytes(Encoding.DER) != data:
            raise ValueError(f"{name} DER round trip failed")
        files[name] = cert
    suffix = ".demo.amazontrust.com.cer"
    issuers = [c for k,c in files.items() if not k.endswith(suffix)]
    for status in ("expired", "revoked", "valid"):
        for family in range(1, 5):
            label = f"{status}.rootca{family}"
            leaf = files[label+suffix]
            issuer, = [c for c in issuers if c.subject == leaf.issuer]
            leaf.verify_directly_issued_by(issuer)
            result.append((label,leaf,issuer))
    return result


def main():
    out = csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(["label","issue_date","leaf_bytes","issuer_bytes","issuer_sha256"])
    for label,leaf,issuer in chains(*sys.argv[1:]):
        encoded = issuer.public_bytes(Encoding.DER)
        out.writerow([label, leaf.not_valid_before_utc.date(),
                      len(leaf.public_bytes(Encoding.DER)),len(encoded),
                      hashlib.sha256(encoded).hexdigest()])


if __name__ == '__main__':
    main()
