# Archived root DNSSEC inputs

Tony Finch's [saveroot repository](https://github.com/fanf2/saveroot/blob/bda1b455c6f3e53cf7890b8e2c8b190c423c83c7/README.md) records root zone transfers and flags gaps in its history. We selected the last archive entry touching the file `root` on each UTC day from 16 January through 12 February 2021, inclusive, ordered by the repository's commit history. These are the last 28 consecutive days in the history ending at [bda1b45](https://github.com/fanf2/saveroot/commit/bda1b455c6f3e53cf7890b8e2c8b190c423c83c7). The daily samples show only one moment per day. Commit timestamps are proxies for observation times. They need not match signature inception, actual publication, acquisition by any particular resolver or the first availability of a new signature.

## Reproduction from archived inputs

The study distributes measurements, identifiers and original code. It does not redistribute zone text, public keys or signatures. The archive README discusses the uncertain copyright status of the zone. Terms of upstream materials remain separate from the code license.

Each row in `archive.csv` identifies a GitHub file at `https://github.com/fanf2/saveroot/blob/COMMIT/root`, substituting the full commit hash. The commit_utc value is the Git author timestamp in UTC. The root_blob column records the upstream Git blob identifier reported by GitHub for the whole file. We obtained lines 1–27, retained all 21 lines beginning with a literal dot and tab (the apex records), preserved the internal whitespace and appended a single LF after each line. The apex_sha256 column is the SHA-256 digest of exactly this byte string. The verification script checks these digests. We did not independently hash the full zone.

To rerun, place all 28 local snapshots in one directory, naming each file by its full commit hash without an extension. Each file can contain either the complete archived root file or the first 27 lines. With Python 3.12 and cryptography 50.0.0, run from the directory containing this document.

```sh
python3 -B extract.py /path/to/snapshots | cmp - observations.csv
```

The script makes no network requests. It is specialized to the fixed record set and encodings of the pinned inputs. It checks for 21 apex records, including four RRSIGs, per snapshot. It matches the SHA-256 DS digest of key tag 20326 against the historical KSK-2017 value reproduced in [RFC 9718 §2.3](https://www.rfc-editor.org/rfc/rfc9718.html#section-2.3). This fixed reference supports historical replay only. It does not implement trust-anchor maintenance.

After verifying the DNSKEY RRset under that key, the script verifies the NS, SOA and NSEC RRsets under key tag 42351. It constructs canonical data using [RFC 4034](https://www.rfc-editor.org/rfc/rfc4034.html) and [RFC 4035 §5.3](https://www.rfc-editor.org/rfc/rfc4035.html#section-5.3) and uses the cryptography library for RSA/SHA-256 verification. It checks the time interval at the archive timestamp, owner, signer, key tag and TTL fields. This is a fixture consistency check, not a general DNSSEC resolver. All 112 signature occurrences passed, with 88 distinct (covered type, inception) pairs. DNSKEY had four distinct inception times spaced ten days apart. The other three types each had 28 distinct inception times. These gaps need not describe all signing events.

## Data definitions

Each row of `observations.csv` gives the observation timestamp, SOA serial, covered type, TTL, signature inception and expiration as Unix seconds, their difference (lifetime), seconds from observation to expiration (remaining), key tag, signature length in bytes and cap_at_commit. The covered RRset TTL, signature TTL and signed Original TTL coincide in every sample. The last column is the minimum of that common value and remaining time, the upper bound from [RFC 4035 §5.3.3](https://www.rfc-editor.org/rfc/rfc4035.html#section-5.3.3). It is not an observed cache duration. In all 112 observations the TTL was below the remaining signature lifetime. Neither post-quantum signatures nor resolver behavior are measured by this historical sample.
