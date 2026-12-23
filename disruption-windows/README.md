# When Disruption Limits Interact

**Edgar Uribe · 23 December 2026 · Working paper**

[Read the preprint](Disruption-Windows.pdf) · [LaTeX and references](paper/main.tex) · [BibTeX](../papers/cite/Disruption-Windows.bib) · [RIS](../papers/cite/Disruption-Windows.ris)

A key relay has a finite reserve, a spacing rule between route changes and a cap on starts per rolling day. Can it keep serving traffic through every allowed sequence of changes? The answer depends on whether the same history can satisfy both rules.

**The mathematical result.** Two planners could agree on the first event, last event, count and minimum possible elapsed time while their combined estimate exceeds the actual reserve by an arbitrarily large factor. Sections 7–12 construct a family with a sharp inspection threshold. On that family, checking a strategically chosen two-thirds of the interior positions suffices. Every smaller fixed fraction can still leave unbounded overestimation. The positions must be named before the planners choose their histories. This result concerns a particular comparison procedure. It gives no universal sampling rule. Sections 3–5 give an exact alternative and recover a schedule that attains the peak.

## What changes in the replays

- **Railway QKD.** At an illustrative 2,100 normalized rate-seconds, six of 90 COW policies fit the exact calculation despite failing a check that already matched both endpoints and count. An additional elapsed-time test recovered all six decisions. They also held under both ways of filling gaps in measured rates and with unrestricted real start times. At 1,100 on T12, no decision changed.
- **Quantum link approvals.** With a 0.25 ms modeled hold, every job still cleared by the next release. In heavier scenarios the choice to carry a backlog across experimental runs affected 19 of 152 peaks.
- **Post-quantum TLS.** One 81.21 ms estimate fell to 67.91 ms when all limits were enforced on the same eligible offers. Both miss the 50 ms deadline. Across 220 cases none of the pass decisions changed relative to even the better of the single-rule estimates.

These are modeled interventions on measured rates, request times and local byte counts. No live network was tested. The number of policy combinations is a sensitivity analysis. It does not estimate the fraction of operators affected.

## Reproduce

Use a checkout of this collection, including the sibling projects. Tested locally with Python 3.12.16, NumPy 2.3.5 and a 64-bit environment. From this folder, run in Bash with the original files already present. No network is needed for the tests.

~~~sh
set -eo pipefail
python3 -B oracle.py | cmp - checks.json
python3 -B mixed_check.py | cmp - mixed_checks.json
python3 -B anchors.py | cmp - anchor_checks.json
python3 -B sharp.py | cmp - sharp_checks.json
python3 -B study.py inputs inputs/link.zip | cmp - results.json
python3 -B continuum.py inputs results.json | cmp - continuous.json
python3 -B delft_check.py inputs/link.zip ../refresh-capacity/extension/offer.csv results.json | cmp - delft.json
~~~

The first four programs use constructed tests. The main replay may take several minutes. To rebuild the paper run pdflatex twice on main.tex in the paper folder using TeX Live with Latin Modern, AMS, booktabs, geometry, fancyhdr, xcolor, tabularx and hyperref.

### Inputs and attribution

1. Save **data_COW.txt** and **data_T12.txt** unchanged in inputs from [Jiří Weiss’s railway QKD deposit](https://doi.org/10.5281/zenodo.15873852). The [parser](../relay-handoff/rates.py) and [continuous check](continuum.py) verify the original file digests. We integrate normalized held rates and add modeled duplicate consumption.
2. Save the [4TU experimental archive by Pompili, Delle Donne et al.](https://doi.org/10.4121/16912522.v1) as **inputs/link.zip**. The optional [download helper](../quantum-authorization/link_trace.py) accepts the path followed by `--download`. The replay checks [archive and table digests](../quantum-authorization/extension/rolling.py), reads only two September 2021 timing tables and derives gaps and relative releases.
3. The [88 measured TLS exchanges](../refresh-capacity/extension/offer.csv) are already in this collection. See the [measurement procedure](../refresh-capacity/extension/) for generation and scope. The new replay consumes recorded sizes.

The two original data deposits are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source measurements are not redistributed in this folder. The [MIT license](LICENSE) applies only to original Python code. The manuscript and third-party material retain separate terms.

### Reading the outputs

In [results.json](results.json), divide each score by **scale** to get normalized rate-seconds for rail or milliseconds for queues. Labels **short**, **long**, **separate**, **mixed** and **joint** mean S, T, R, M and J in Section 6. **gap** and **width** are start-to-start seconds on rail, request indices for approvals, or microseconds for TLS. **k** is the allowed rolling count. **depth** is the largest feasible count anywhere on the record. **witness** stores a peak schedule in zero-based indices of eligible candidates, which for TLS are only the offers. **nominal** and **single** include zero and up to one disruption respectively.

[continuous.json](continuous.json) uses integer billionths of normalized rate-seconds and removes the rail start grid. [delft.json](delft.json) independently checks the gate and TLS scores, using the same scale fields. Its **reset** column excludes cross-run gaps. Both scripts consume the recorded outputs for comparison. Neither imports the main algorithm.

See [envelope.py](envelope.py) for the solver, [study.py](study.py) for the scenarios, [oracle.py](oracle.py) and [mixed_check.py](mixed_check.py) for exhaustive checks, and [anchors.py](anchors.py) and [sharp.py](sharp.py) for the rank constructions and independent obstruction checks.
