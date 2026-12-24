# When Can Archival Timestamp Budgets Be Shared?

**Edgar Uribe — research preprint, December 24, 2026**

[Read the paper](Archive-Windows.pdf)

Exact scheduling of archival commitment renewal across allowed windows with two Merkle proof-depth budgets. The paper derives an integer difference-constraint reduction and emits verifiable negative-cycle infeasibility certificates. It incorporates actual public release-asset creation dates as an illustrative workload, with hypothetical renewal windows and depth caps.

In the selected modeled replay, four signed roots per day suffice at peak rather than five with separate class calendars or 16 with one root per object. The local fixture verified 159 ML-DSA-65 signatures and 685 SHA-384 Merkle membership paths. These signed synthetic commitments are not trusted timestamps, an RFC 3161 service, or a complete implementation of Evidence Record Syntax. The workload is not observed timestamp traffic.

## Reproduction

From this folder, with Python 3.12 and assertions enabled:

```sh
python -B test.py
python -B replay.py
python -B fixture.py
sha256sum -c SHA256SUMS
```

The fixture requires cryptography 50.0.0 with ML-DSA-65 support. It creates a temporary in-memory signing key and does not retain keys or contact a server. The test suite compares 6,400 seeded instances with an independent placement oracle.

See `data/README.md` for provenance and `paper/main.tex` for the complete proof, references and limitations.

Rebuild the PDF with two passes of pdflatex in the paper directory (standard TeX Live, Latin Modern and AMS packages). MIT applies to original code only; the paper and public input records have separate terms.
