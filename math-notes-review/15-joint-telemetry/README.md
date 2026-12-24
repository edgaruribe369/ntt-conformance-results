# What Separate Timers Reveal About Encrypted Recovery

Edgar Uribe · Working paper 15 · 23 December 2026 · Pending author and external review

[Manuscript](main.pdf) · [LaTeX](main.tex) · [Literature and proof review](REVIEW.md) · [Independent finite checks](AUDIT.md) · [BibTeX](https://github.com/edgaruribe369/ntt-conformance-results/blob/main/papers/cite/Joint-Telemetry.bib)

A monitor records stage times during an authorized restore. Which new measurements does it need to compare policies, certify a historical deadline and reserve time for future incidents?

* **Policy comparisons.** With every joint histogram omitting one timer available, more completion rules on a fixed phase partition can share a single set of counters. In a five-timer example with values 0 through 4, one two-phase split needs seven extra readings. Allowing every split raises this to 77. The paper includes an exact reconstruction and bounds for rounded readings.
* **Trace evidence.** In [2,304 local synthetic restores](observations.csv), 384 observations set five deadlines. At 570.500 microseconds, 65 of 1,920 evaluation restores missed. Keeping two unlinked timing lists permits 37–101 misses. Keeping a size bit with each stage narrows this to 37–91. The limit is 96. For just one known deadline, count aligned misses directly.
* **Time budgets.** A separate theorem connects a conditional delay bound to the [checkpoint study](../10-11-checkpoint-recovery/main.pdf). Future service needs a bound after every allowed history. The measurements alone cannot supply that promise.

## Replicate the analysis

Use Python 3.11 or later with assertions on. Keep the sibling [checkpoint solver](../11-critical-checkpoints/checkpoint.py). No network or external library is required for these checks.

```sh
python3 -B observation_check.py
python3 -B profiles.py
python3 -B budget.py
python3 -B audit.py
tectonic main.tex
```

The first four commands verify [observations](observations.csv), [rounding](rounding.csv), [held-out cumulative counts](recovery.csv) and [conditional budgets](admission.csv). Tectonic is needed only to rebuild the PDF. The main source includes [the measurement study](measurements.tex) and [library references](measurement-bib.tex).

For a fresh local run install PyCA cryptography (tested at 50.0.2) and choose an unused output path. Run `python3 -B measure.py fresh.csv`, then `python3 -B observation_check.py fresh.csv`. The trial uses local temporary files and fresh random objects. Timings vary. The integer-grid and deadline studies apply different rounding rules as specified in the paper. The original tables remain tied to the saved trace.

The report examines availability on a supported path. It does not assess encryption strength or require access to production backup material.
