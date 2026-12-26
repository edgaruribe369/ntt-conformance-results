# Data provenance

The three sources are historical DER-encoded certificate revocation lists preserved as upstream test fixtures. Retrieve the raw file bytes from the pinned revisions for optional re-extraction. Use the local names below in a single directory. The links lead to the upstream file pages. Upstream terms continue to apply. Raw lists, original serial numbers and third-party code are excluded from this project.

| Local filename and upstream source | Issue day UTC | Entries | Retained | Number 120 |
| --- | --- | ---: | ---: | ---: |
| [thawte.crl · Bouncy Castle](https://github.com/bcgit/bc-java/blob/6a46830082e295933bb3dd148cce26e18c4f37eb/prov/src/test/resources/org/bouncycastle/jce/provider/test/ThawteSGCCA.crl) | 2007-11-27 | 1,573 | 657 | 245 |
| [z1.crl · ZCrypto · InCommon](https://github.com/zmap/zcrypto/blob/ba7ada0b0900f46046ff2971e5b74d6dbb514f1a/verifier/testdata/test.crl) | 2018-08-20 | 20,685 | 6,032 | 1,335 |
| [z2.crl · ZCrypto · Symantec](https://github.com/zmap/zcrypto/blob/ba7ada0b0900f46046ff2971e5b74d6dbb514f1a/x509/revocation/crl/test_crl) | 2018-07-31 | 29,408 | 6,843 | 1,583 |

## SHA-256 of the upstream DER bytes

```text
e14a0ae21d9592cf1511f7edabcef9827d6566de5bde8e0b1a2279ee86388a27  thawte.crl
2e38abd004d07b0570835029afdcba59d8082704d49fd6c7203acd89814927a7  z1.crl
3e706e58bf7b999dede539a8dd0538f0dcd8a3c7d8903dcae50f177e14380d7b  z2.crl
```

[extract.py](extract.py) uses Python cryptography. [verify_inputs.py](validation/verify_inputs.py) independently parses OpenSSL command output. Both check file digests and agree on all 411 rows. The digests identify bytes and do not authenticate the historical issuers.

For each list use calendar age in UTC, computed as the issue day minus the revocation day. Retain ages 0 through 179. Number 120 pools ages 136 through 179. The remaining number is 256 minus age, with zero counts kept. The CSV field new_revocations denotes a count used for the synthetic replay. These snapshots can omit released or expired entries, and day zero may be partial.

The local fixture assigns new serials and reasons, compresses one day to one minute, and adds two hold and release sequences. Only these reconstructed lists are signed and measured. Each history uses one key. No issuer operations, original signatures, cache demand, client behavior, outage probabilities, prices or network measurements are inferred from the input data.
