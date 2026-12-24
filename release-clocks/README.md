# Where Release Timestamps Matter for TLS Trust Bundles

Edgar Uribe · Working paper · 23 December 2026 · 17 pages

[Paper](Release-Clocks.pdf) · [Source and proofs](paper/main.tex) · [References](paper/references.tex) · [BibTeX](../papers/cite/Release-Clocks.bib) · [RIS](../papers/cite/Release-Clocks.ris)

**Which date belongs in a certificate review?** A change can reach a source branch long before a package release. Some source states never appear in a sampled release. Count one certificate-day when one certificate appears on just one side of a comparison for a day.

| Certifi history | pip history | Disagreement in certificate-days |
| --- | --- | ---: |
| Source commits | Source commits | 2,165.64 |
| Release dates | Source commits | 2,121.97–2,187.68 |
| Source commits | Release dates | 4,434.69–4,493.69 |
| Release dates | Release dates | 4,392–4,519 |

These are **release-linked source files** over 694 days. Each displayed PyPI upload day is modeled as a UTC interval. The twofold lower bound disappears if each interval can expand independently by 41,307 seconds on both sides, even allowing dates before commits. Erasing the entire increase takes 1,862,426 seconds per side. These are sensitivity thresholds. We did not measure timestamp error, inspect wheel bytes or determine which connections clients accepted.

**Recover missing dates together.** In a separate replay of 92 Node.js releases across five LTS lines, we hid exact update dates within months while retaining fixed line entries and exits. Verifying 15 well-chosen times removes at least 90% of the possible range of the aggregate. Selecting by immediate gain takes 17 and selecting by bundle change size takes 18. Two March 2026 dates each guarantee zero reduction on their own but together resolve 372 certificate-days of uncertainty. If exact times already exist, keep them all.

## Offline reproduction

Use Python 3.10 or later with the standard library. Run from this directory with assertions enabled. The checks were run with Python 3.12.16.

```sh
python -B check.py
python -B study.py | cmp results.json -
python -B sensitivity.py | cmp sensitivity.json -
python -B test_audit.py | cmp audit_checks.json -
```

- [check.py](check.py) validates archive consistency, extremal schedules, selected budgets and containment of measured Node.js totals. It compares 2,569 query subsets with small enumerated histories. [test_audit.py](test_audit.py) checks overlapping windows against finer clocks.
- [study.py](study.py) computes the eight calendars, the measured Node.js timeline and the alternative changelog dates. In [results.json](results.json), areas and widths are certificate-seconds. Divide by 86,400 for certificate-days. In each calendar, `optimal[k]` gives a fixed selection of k timestamps and the worst residual width. Node.js entries also report the conditional bounds after revealing those dates. Selections need not be nested.
- [audit.py](audit.py) handles two ordered histories with overlapping windows. [sensitivity.py](sensitivity.py) uses it to reconstruct [the threshold witnesses](sensitivity.json). In `by_clock`, Certifi is first and pip second. S means source, R means release. Each extremal schedule lists Unix seconds for the updates after the two baselines in project order.
- For the PDF, run `pdflatex -halt-on-error main.tex` twice inside [paper](paper/) with a standard TeX Live installation including Latin Modern. PDF metadata can vary by build.

## Audit the source records

Collection date was 23 December 2026. Each horizon ends at 00:00 UTC on 22 December 2026, excluded. The distributed data are metadata and derived fingerprints. They omit the upstream certificate files.

1. [node.json](node.json) contains GitHub release IDs, tags, publication timestamps, changelog dates and file identities. Start on 1 November 2023. Use [Node.js releases](https://github.com/nodejs/node/releases), excluding drafts and prereleases, with stable three-number tags for lines 18, 20, 22, 24 and 26. Restrict publication times to the [LTS schedule](https://github.com/nodejs/Release/blob/3639df4f7ebaf5084b5b2a64cdb5968d70be050a/schedule.json) using UTC midnight for each date, excluding the end date. Keep the latest eligible release before the start for each already active line. Check [the changelogs](https://github.com/nodejs/node/tree/d70fbd6d984c77bc45a2c2d4daf00b1b25076080/doc/changelogs) separately. Read `src/node_root_certs.h` at each tag.
2. [python.json](python.json) records the visible final [Certifi](https://pypi.org/project/certifi/#history) and [pip](https://pypi.org/project/pip/#history) releases from 27 January 2025 plus the two preceding baselines. For each version page, compare the universal wheel name and SHA-256 with the provenance subject, identify the publishing commit and compare it with the tag commit. Read the path at that commit. The wheel digest is transcribed metadata. The raw file digest is computed. The displayed date can depend on localization. For a future exact-time replication, match the filename and digest in the [PyPI JSON API](https://docs.pypi.org/api/json/) before reading the upload timestamp.
3. [source.json](source.json) lists 49 records selected from the [prior manifest](https://github.com/edgaruribe369/ntt-conformance-results/blob/696c1f780727d383b5707a89d69cc085dc09ef5e/trust-history/manifest.json), including one baseline per source. Use the listed repository, commit and path. Do not substitute the tag date for a source commit or a release publication.
4. To recheck the bytes from existing full local Git copies, export each file unchanged under its recorded `blob` name in a separate cache. For example, run `git -C /path/to/node cat-file blob v18.18.2:src/node_root_certs.h > cache/2d30eef6192d057c7ca7541ad742ecb3332a8301` after creating the cache. Check each tag or commit mapping even when a blob repeats. Then run `python -B inventory.py cache`. This verifies Git object IDs, raw SHA-256, distinct counts and [sets.json](sets.json). The 37 files span 166 SHA-256 fingerprints of DER certificates. Bit i of a hex mask corresponds to the zero-based index i in the ordered fingerprint list. The parser targets the pinned files only.

## Scope and terms

The source history and the earlier [snapshot study](../trust-history/) share data. The earlier question concerned which states to retain. Here every state is available, with uncertainty in its date. No peer review or venue acceptance is implied. The [MIT license](LICENSE) applies only to the original Python code. The manuscript and data are outside that grant. Upstream materials retain their own terms.
