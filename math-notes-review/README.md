# Mathematics working papers

Edgar Uribe · 23 December 2026 · Pending author and independent review

These papers develop eight questions from [Anthropic's original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9). Each starts with a mathematical problem, proves a result under stated assumptions and tests where that result would matter in a practical decision. The studies distinguish model calculations from reanalysis of published data. None reports a new hardware experiment.

Start with the newest studies on [finite majority decisions](07-sequential-majority/main.pdf) and [polarizer stacks](08-polarizer-stacks/main.pdf). See the [two-pass literature review](PRIOR-WORK-4.md) and [222-note screening record](screening-4.csv). Earlier reviews and screening records cover [papers 5 and 6](PRIOR-WORK-3.md) ([screening](screening-3.csv)) and [papers 3 and 4](PRIOR-WORK-2.md) ([screening](selection.csv)).

## 1. Optimal Bernoulli Schedules for the Boolean OR Function

[PDF, 9 pages](01-singleton-schedules/main.pdf) · [LaTeX](01-singleton-schedules/main.tex) · [Code and tables](01-singleton-schedules) · [Note 209](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real/README.md)

The paper derives the leading cost and limiting distribution of independent sampling rates under varying error targets. The theorem assumes the population ceiling and the negative logarithm of the allowed error both diverge. It concerns the singleton construction, with no claim of a better unrestricted degree bound.

For a slotted channel with at most 4,096 simultaneous stations and a one-in-a-million failure target, the finite calculation rules out fewer than 95 slots. A tested list uses 165. Interleaving those rates cuts mean full-load delay from 127.18 to 12.43 slots. A 5% chance of losing a clear packet makes the original list miss the target. A separate construction accounts for this loss.

- [36 schedule comparisons](01-singleton-schedules/bench.csv) cover deadline, attempts and latency.
- [Nine integer lower bounds](01-singleton-schedules/dual.csv) apply to all real rates in the stated model.
- [Eight stress cases](01-singleton-schedules/stress.csv) cover ordering, loss and overload.

## 2. Averaging Copy Penalties in Quantum Entropy Inequalities

[PDF, 11 pages](02-entropy-symmetry/main.pdf) · [LaTeX](02-entropy-symmetry/main.tex) · [Code and tables](02-entropy-symmetry) · [Note 220](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality/README.md)

Averaging and a bound on the cost of changing representatives give a smaller coefficient for the same 28-register inequality. Starting with the intermediate theorem in the release's Lean source gives 1,190.7 in place of the displayed 100,000. The stronger value 1.7 **depends on a separate preprint by Peng**. No claim of optimality or independent formal verification is made.

The laboratory study shows how to check signed conditional entropies, recognize when a simpler estimate wins and propagate uncertainty in 122 marginal entropies. A small residual can be explained by measurement error. Purity alone is insufficient to recover the input entropies.

- [Exact coefficient checks](02-entropy-symmetry/certificates.py) cover the symbolic reductions and the formal witness.
- [Eight analytic states](02-entropy-symmetry/examples.csv) include GHZ blocks, a Bell pair and noisy classical registers.
- [Seven uncertainty levels](02-entropy-symmetry/uncertainty.csv) show how conservative error estimates change with precision.

## 3. Noise and Storage Limits for Balanced Two-Read Measurements

[PDF, 12 pages](03-balanced-readouts/main.pdf) · [LaTeX](03-balanced-readouts/main.tex) · [Code and tables](03-balanced-readouts) · [Note 206](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000206-real-ldc-superpolynomial-length/README.md)

Two linear measurements can cancel an unknown common baseline. The bank must also spread each target's requests across many settings. For $k$ coordinates and an integer support size $s$, the exact minimum bank at the variance floor contains $2^s k/\gcd(k,s)$ rows. The paper gives the weighted equality conditions, a stability estimate and a sharp outage rule.

In a twelve-channel model, four active coordinates give 48 rows at minimum noise. If two rows can be unavailable and at most 5% of pairs may touch them, maintaining that noise floor takes **240 independently addressable rows**. At 20 samples per second, a full scan rises from 2.4 to 12 seconds before switching delays. The noise inputs come from Texas Instruments. The fixture and timing are modeled.

- [78 catalogs](03-balanced-readouts/supports.csv) and [21 translated banks](03-balanced-readouts/stability.csv) test the mathematical identities.
- [108 converter cases](03-balanced-readouts/converter.csv), [112 drift scenarios](03-balanced-readouts/scenarios.csv) and [72 outage decisions](03-balanced-readouts/availability.csv) test the operating assumptions.

## 4. Shared Noise and the Cost of Random Parity Simulation

[PDF, 12 pages](04-shared-noise/main.pdf) · [LaTeX](04-shared-noise/main.tex) · [Code and tables](04-shared-noise) · [Note 208](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/README.md)

An environment shared by every block of an input can change whether a randomized parity rule exactly reproduces the output law. The paper gives a criterion for the exact uniform error, a second certificate when coefficient signs change, sharp bounds given mean and variance, and an explicit [sampler](04-shared-noise/sampler.py).

With a one-in-a-million bypass rate and 16 three-input blocks, a model that redraws the environment per block misses by up to **0.583 parts per million**. The best signed-parity mixture reduces this to **0.355**. The improvement changes the decision for a 0.4 ppm budget but leaves little room for calibration error. Every bypass rate here is hypothetical.

- [200 moment cases](04-shared-noise/moments.csv) and [120 two-state channels](04-shared-noise/rare.csv) compare exact simulation and approximation.
- [Every input type for seven sizes](04-shared-noise/patterns.csv) and [detection thresholds](04-shared-noise/trials.csv) test the risks of validation by random samples alone.

## 5. Ambiguity in Cyclic Records with a Minimum Transition Spacing

[PDF, 14 pages](05-cyclic-records/main.pdf) · [LaTeX](05-cyclic-records/main.tex) · [Code and tables](05-cyclic-records) · [Note 181](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000181-shift-conjugacy-decidable/README.md)

Can a receiver recover an entire record from delayed comparisons? The paper counts available changes in circular binary records where adjacent transitions are forbidden. It derives a Poisson limit for ambiguity, a separate limit for optimal reconstruction and an exact reference budget for guaranteed recovery.

At width 128, the uniform model needs 32 passes to meet a one-per-million ambiguity budget. Giving each additional transition 90% of its original relative weight makes the same setting miss that target. A ranked **89-bit reference** guarantees recovery from clean observations at every pass count. The paper prices a fallback when the original remains available.

- [Exhaustive results](05-cyclic-records/exact.csv) cover 1,118,091 source and lag combinations. [24 pass thresholds](05-cyclic-records/thresholds.csv) use integer comparisons.
- [52 weighted scenarios](05-cyclic-records/skew.csv) and [409 label budgets](05-cyclic-records/labels.csv) show where a different source or a few extra bits change the decision.
- [Reference encoder](05-cyclic-records/reference.py) and [receiver check](05-cyclic-records/multiplicity.py) implement the two operating choices.

## 6. Optimal Random Tests for a Paired Hyperplane Cover

[PDF, 13 pages](06-private-witnesses/main.pdf) · [LaTeX](06-private-witnesses/main.tex) · [Code and tables](06-private-witnesses) · [Note 218](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/README.md)

A test pattern exposes a missing detector when that detector alone would have fired. The paper proves a fixed-deadline balancing result for independent pairs, locates the optimal mismatch probability and certifies minimum integer test counts. A historical seven-weight hardware menu provides a practical comparison.

At 32 pairs, 99% coverage takes **687 patterns** with tuned stationary independent excitation. Restricting each independent input to the seven weights raises the minimum to 77,661. Direct selection guarantees coverage in 33. One half-visible local detector raises the tuned setting's requirement to 824. These figures describe test lists under a model, without estimating the probability a shipped device is defective.

- [75 certified optima](06-private-witnesses/optimality.csv) compare achievable counts and universal lower bounds within the stationary class.
- [114 deadlines](06-private-witnesses/deadlines.csv), [85 stress cases](06-private-witnesses/stress.csv) and [34 limit comparisons](06-private-witnesses/limit.csv) separate fixed counts, random deadlines and approximate limits.

## 7. The Exact Cost of Reading a Finite Majority

[PDF, 16 pages](07-sequential-majority/main.pdf) · [LaTeX](07-sequential-majority/main.tex) · [Code and tables](07-sequential-majority) · [Note 151](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas/README.md)

How early can an ensemble return its final vote? The paper uses an ordering of absolute leads to identify the worst expected reading cost and decision error. It computes an exact tradeoff by mixing two policies at the outset, with a separate version for a hard deadline.

With 127 votes, a guaranteed lead of at least 31 and a 1% disagreement limit, the optimal worst-case mean is **26.91 reads**, compared with 51.18 for the best randomized length chosen before observing votes. On held-out inputs from the Wine dataset, 24 of 178 vote lists violated that margin. Their inclusion raised overall expected disagreement to 1.57%. Agreement with the full ensemble and accuracy against labels are separate outcomes.

- [64 designs](07-sequential-majority/designs.csv), [exact certificates](07-sequential-majority/certificates.csv) and [1,199 segments](07-sequential-majority/frontier.csv) show the cost across budgets.
- [87 deadline calculations](07-sequential-majority/CAPS.md) distinguish average work from the last possible read.
- [The Wine experiment](07-sequential-majority/WINE.md) includes an offline evaluation and a reproducible five-fold refit.

## 8. Robust Angle Design for Cascaded Polarizers

[PDF, 18 pages](08-polarizer-stacks/main.pdf) · [LaTeX](08-polarizer-stacks/main.tex) · [Code and tables](08-polarizer-stacks) · [Note 191](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable/README.md)

How much light can a sequence of imperfectly aligned polarizers transmit? The paper derives a sharp geometric-mean guarantee for dependent errors and separately optimizes minimum power. For a 90° turn at 98% aligned transmission, five degrees of mounting uncertainty move the best count from eleven gaps to seven under the geometric criterion.

In one deliberately uneven tolerance profile, optimizing the geometric mean leaves the weakest assembly at 24.57% of normalized power. Optimizing the minimum raises it to **26.75%**. A detector requiring 25% changes the design decision. The numerical guarantee assumes ideal projection after accounting for insertion loss. Residual coherent leakage can be large enough to matter.

- [2,170 modeled configurations](08-polarizer-stacks/grid.csv), [70 count searches](08-polarizer-stacks/optima.csv) and [72 bias cases](08-polarizer-stacks/means.csv) quantify sensitivity.
- [34 certified bounds](08-polarizer-stacks/RIGOROUS.md) and [an unequal-radius counterexample](08-polarizer-stacks/FLOOR.md) test the minimum-power calculation.
- [A laboratory sweep](08-polarizer-stacks/SWEEP.md) checks angular response. [66 coherent examples](08-polarizer-stacks/extinction.csv) examine the limits of the idealized model.

## Reading the numerical bounds

The two integers labelled `upper_units` and `scale` in the slot study represent the per-rate upper bound $D_u$. The last column is the resulting integer lower bound on slots.

The entropy paper rounds the trace-distance thresholds to three significant digits. For a strict 0.01-bit tolerance, round **down** before using a threshold. In particular, use $4.66 \times 10^{-9}$ or smaller for the averaged Lean comparison. The calculated crossing is about $4.66794 \times 10^{-9}$. Rounding it to $4.67 \times 10^{-9}$ for display would give a tolerance slightly above 0.01 if used as an input.

## Reproduction

Run the following from this directory with Python 3.11 or later, without optimization. Testing needs only the standard library.

```sh
python3 -B verify.py          # papers 1 and 2
python3 -B verify-next.py     # papers 3 and 4
python3 -B verify-third.py    # papers 5 and 6
python3 -B verify-fourth.py   # papers 7 and 8
```

To rebuild the PDFs with Tectonic, keep each main source beside its figures. Rebuilding a PDF may change its byte hash.

```sh
python3 -B figures.py
python3 -B figures-next.py
python3 -B figures-third.py
python3 -B figures-fourth.py
tectonic 01-singleton-schedules/main.tex
tectonic 02-entropy-symmetry/main.tex
tectonic 03-balanced-readouts/main.tex
tectonic 04-shared-noise/main.tex
tectonic 05-cyclic-records/main.tex
tectonic 06-private-witnesses/main.tex
tectonic 07-sequential-majority/main.tex
tectonic 08-polarizer-stacks/main.tex
```

[Checksums](SHA256SUMS) · [Literature comparison for the first nine papers](PRIOR-WORK.md) · [Seven earlier working papers](../crypto-notes-review/README.md)

ChatGPT assisted with research, proof development, writing and implementation. These are GitHub working papers. No arXiv endorsement, peer review, priority claim or cryptographic security conclusion is implied.
