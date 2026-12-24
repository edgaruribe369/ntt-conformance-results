# Which Clients Can Finish a Root Rotation?

**Edgar Uribe** · Working paper · 24 December 2026

[PDF](paper/Root-Windows.pdf) · [Source](paper/main.tex) · [References](paper/references.bib) · [Data provenance](PROVENANCE.md) · [Citation](CITATION.cff)

TUF clients that store each verified root can resume through a sequence of newer roots. Given the ordered file sizes and a calendar of contacts, the planner reports the oldest persisted root version that can finish under a stated interruption budget. It can construct a failing schedule for an older starting version.

In the classical Sigstore archive replay, the total is **85,500 bytes** and at least **91,000 bytes** remain after any one modeled outage. One schedule still falls a version short. Swapping its last two windows makes all single-outage scenarios finish. In the signed ML-DSA-65 fixture replay, only one of 16 chains finishes after every single outage. It transfers **5,540 more bytes** than a chain with the same peak file size.

These are local signature checks, recorded metadata sizes and a modeled calendar. The endpoint is the last persisted root. Real clients also need the implementation's expiry and full refresh checks. Treat the recurrence as a planning tool and use the witness for local replay. It changes neither verification rules nor issued root histories.

## Reproduction

Run from this directory with Python 3.12 and assertions enabled.

```sh
sh test.sh
```

The main test enumerates possible outages and stop points to check the calculated starting versions and recompute the paper's scenarios. The independent verifier uses its own forward and backward recurrences across availability bounds. The dominance and uniform-window checks validate the paper's examples and cover generated cases.

For the signed size check, install a local Python environment with cryptography 50.0.0 or compatible ML-DSA support and run the following in the repository checkout. The script signs ephemeral lab data and checks both thresholds through the existing fixture. It verifies 15 edge sizes and 48 signed transitions across the 16 chains.

```sh
PYTHONPATH=../root-rotation python3 -B verify_fixture.py
```

The study's archived outputs and provenance describe full local signature reproduction with pinned upstream data. The archive files themselves are not bundled. The byte counts saved for `study.py` are sufficient to reproduce the hypothetical schedules offline. `paper/build.sh` builds the PDF with LaTeX and BibTeX.

The MIT license covers the original software only. Archive material remains under its upstream terms. The manuscript and measurements are separate.
