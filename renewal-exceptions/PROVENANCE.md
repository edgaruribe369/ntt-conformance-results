# Archived public certificate validity bounds

The source is the [public CT regression fixture](https://github.com/reloading01/certstream-server-rust/blob/5da9229a61c73795ae72531e54adffbb9c262c3a/tests/fixtures/parser_snapshots/live_ct.json) from reloading01/certstream-server-rust at commit 5da9229a61c73795ae72531e54adffbb9c262c3a, dated 20 May 2026. The [fixture generator](https://github.com/reloading01/certstream-server-rust/blob/5da9229a61c73795ae72531e54adffbb9c262c3a/tests/parser_snapshot.rs) sampled windows of records from certificate transparency logs. The pinned file contains 20 records from Google Argon2026h2 and 20 from Cloudflare Nimbus2026. Selection was for software regression testing. These two logs are not necessarily the issuers of the certificates.

## Local reproduction

Use the pinned static JSON file as input to extract_dates.py with Python 3.12 and cryptography 50.0.0. The extraction works offline. The JSON and original certificate contents are not redistributed.

    python3 extract_dates.py /path/to/live_ct.json > validity.csv
    sha256sum validity.csv

- Input SHA-256 is a8b23fd68eee37e487d441c82b5602e6997eaa4df942556fa00fe3bc181124ca.
- Output SHA-256 is 4104717ef1be7486fafefe991d1d7d66eb72b3c5b2bb8d83f3f58eec1adab801.

The extractor reads each archived [RFC 6962 section 3.4](https://www.rfc-editor.org/rfc/rfc6962#section-3.4) leaf, removing 14 precertificates. For the 26 remaining distinct DER X.509 certificates it checks the fingerprint and dates against the stored parser output and requires a non-CA basic constraint and server authentication extended key usage. No path building, trust decision, revocation check or CT inclusion proof is performed. Ten final entries come from Argon and sixteen from Nimbus. Equal validity pairs are preserved for distinct certificates. There are 14 distinct pairs.

The CSV has only integer UTC Unix seconds for [RFC 5280 section 4.1.2.5](https://www.rfc-editor.org/rfc/rfc5280#section-4.1.2.5) notBefore and notAfter, sorted by start then end. The validity period includes both endpoints. These fields identify validity bounds. They do not establish issuance time, installation, replacement, subscriber grouping, enrollment delay, outage membership, or capacity. Any mapping from these boundaries to a release time, exclusive installation deadline or shared fleet is modeled. Counts from these two short log windows do not support estimates of fleet prevalence.

## Source terms

The upstream [repository license](https://github.com/reloading01/certstream-server-rust/blob/5da9229a61c73795ae72531e54adffbb9c262c3a/LICENSE) is reproduced below for attribution. Third-party certificate contents retain their applicable terms. The local output retains only extracted factual dates.

MIT License

Copyright (c) 2025 reloading01

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
