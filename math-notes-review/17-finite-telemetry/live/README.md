# What Does a Recovery Total Tell Us?

Edgar Uribe · Companion to working paper 17 · 23 December 2026 · AI-assisted, awaiting author and external review

[16-page manuscript](main.pdf) · [LaTeX](main.tex) · [Paper 17](../main.pdf) · [Prior work](PRIOR-WORK.md) · [Research program](../../RESEARCH-PROGRAM.md) · [BibTeX](https://github.com/edgaruribe369/ntt-conformance-results/blob/main/papers/cite/Recovery-Totals.bib)

**Two cohorts each returned 791 timely records out of 800. Only one passed.** The 200 µs window was chosen after the first service run. In the repeat, all records of both cohorts were current and the timings produced this contrast without scripted delays. It persists from 197,708 ns inclusive to 200,584 ns exclusive. Section 8.3 explains why. The policy requires 95 timely records in each class.

| Repeat cohort | Classes 1–4 | Classes 5–8 | Total | Verdict |
|---|---|---|---:|---|
| Clear, trial 1 | 100, 100, 100, 95 | 100, 100, 100, 96 | 791 | Pass |
| Clear, trial 2 | 100, 100, 100, 97 | 100, 100, 100, 94 | 791 | Fail |

[Raw times for the repeat](repeat/restores.csv) · [Reproduce the contrast](timed.py) · [Primary timings](trace/restores.csv) · [CPU comparison](bench/)

## Findings and limits

- **Theorem 7** gives the exact condition under which retaining the total costs no extra reachable states over the optimal reversible quota report. All classes must allow the same number of misses. An unequal example goes from 16 to 18 states, or four to five bits.
- **Theorem 9** gives a family where the abstract state count fits in one fewer bit than ordinary wrapping binary counters require. The smallest case has limits 6, 6, 6 and quotas 2, 4, 4. It needs 15 unrestricted states or 32 binary-counter states.
- **Theorem 10** implements the common-slack integer quotient with a carry operation. At eight classes and quotas of 95 in 100, the group label takes 28 bits. A supplement alone needs 19 only if the correct total is already available. The [interval rule](uncertain.py) detects when a bounded total requires waiting.
- **Implementation choice.** Plain 16-bit words ran fastest. Packed full counts also took less CPU than the carry method. The latter cuts the eight-class payload from seven bytes to four. Use the simpler method where affordable. A passing report can identify every class count, so restrict access to the internal audit state.

## Run the offline checks

Use Python 3.11 or later, standard library only. Keep the mathematics directory intact. From `math-notes-review` run `python3 -B verify-live.py`. It checks the manifest and all the following programs. Run individual commands from this companion directory.

| Command | What it checks |
|---|---|
| `python3 -B audit_total.py` | Exhaustive small group kernels, narrow third class, three identical presence tests and the 19-bit example. |
| `python3 -B joint.py` | Permutations, per-total generating functions and exact two-class counts. |
| `python3 -B binary.py` | Power-of-two restrictions and 43,674 explicit pairs of opposite decisions. |
| `python3 -B carry.py` | 399,594 legal count vectors, including unequal quotas with equal slacks. |
| `python3 -B uncertain.py` | 185,664 interval queries checked by direct enumeration. |
| `python3 -B protocol.py` | Schedule, generation, signed corrections, collector responses and reconstructed primary cohort CSV. |
| `python3 -B summary.py` and `python3 -B summary.py repeat` | Both runs, latency tables, decision counts, model inputs and malformed manifest rejections. |
| `python3 -B timed.py` | Offline replay at two time windows plus the endpoints of the observed contrast. |
| `python3 -B bench/compare.py` | Five implementations, signed histories and the 210 archived timing blocks. |

## Run a fresh service locally

Use a POSIX host with Python and the PyCA cryptography package installed. The saved trials used Darwin 24.6.0 arm64, Python 3.12.14, SQLite 3.53.1 and cryptography 50.0.2. Allow space for a temporary archive of 261 MB of record content plus database overhead. Choose an unused output path. No credentials or network listener are required.

```sh
python3 -B service.py fresh
python3 -B summary.py fresh
```

The service builds fresh keys and synthetic records in a temporary directory, opens the rewrapped records through a fresh process and checks generation in a separate application process. It uses private socket pairs. It removes the temporary archive and journal upon normal completion. Each saved trial directory contains only four CSV files. Run `tectonic main.tex` to build the paper. Rebuilding a PDF can change its checksum.

## Reading the evidence

[Primary run](trace/) and [same-host repeat](repeat/) contain 12,000 records each. In each run, all records opened and 381 were deliberately stale. Five methods all agreed with the 15 validation decisions after clean collector restarts. A global threshold alone falsely passed six of the nine deliberately failing cases in each run. Case counts describe designed contrasts. The two runs reuse the schedule and do not give independent production failure estimates.

- `restores.csv` records one completed request per row. The slot divided by 100 and rounded down gives the zero-based class. `current` marks generation two. Round-trip times include the read, unwrap, authenticated opening, interprocess exchange and application validation. They exclude journal work and startup.
- `journal.csv` holds one row per original update. `label_ns` includes all five encodings. The column named `replay_ns` measures the append and acknowledgment round trip for one update. It does not measure full replay.
- `checks.csv` records pending, duplicate and conflict checks and five live validation-only decisions. The total for the supplement comes from a separate tally of the same validation stream. Production use would require trustworthy alignment and audit integrity.
- `cohorts.csv` summarizes each trial and case. The provisional opening flag is one because opening errors abort the harness. The 5 ms column is an offline sensitivity check. The exploratory 200 µs comparison is also computed offline.

The collector tests clean restarts and duplicate reconciliation. Crash safety, authorization failures, production key management, actual fleet traffic, peak memory and human recovery time remain outside these measurements.
