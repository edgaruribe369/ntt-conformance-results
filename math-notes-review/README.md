# Mathematics working papers

Edgar Uribe · 23 December 2026 · Pending author and independent review

These papers develop two questions from [Anthropic's original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9). Each starts with a mathematical problem, proves a result under stated assumptions and tests where that result would matter in a practical decision. The examples are calculated models. Neither paper reports hardware measurements.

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

## Reading the numerical bounds

The two integers labelled `upper_units` and `scale` in the slot study represent the per-rate upper bound $D_u$. The last column is the resulting integer lower bound on slots.

The entropy paper rounds the trace-distance thresholds to three significant digits. For a strict 0.01-bit tolerance, round **down** before using a threshold. In particular, use $4.66 \times 10^{-9}$ or smaller for the averaged Lean comparison. The calculated crossing is about $4.66794 \times 10^{-9}$. Rounding it to $4.67 \times 10^{-9}$ for display would give a tolerance slightly above 0.01 if used as an input.

## Reproduction

Run the following from this directory with Python 3.10 or later, without optimization. Testing needs only the standard library.

```sh
python3 -B verify.py
```

To rebuild the PDFs with Tectonic, keep each main source beside its figure. Rebuilding a PDF may change its byte hash.

```sh
python3 -B figures.py
tectonic 01-singleton-schedules/main.tex
tectonic 02-entropy-symmetry/main.tex
```

[Checksums](SHA256SUMS) · [Literature comparison for all nine papers](PRIOR-WORK.md) · [Seven earlier working papers](../crypto-notes-review/README.md)

ChatGPT assisted with research, proof development, writing and implementation. These are GitHub working papers. No arXiv endorsement, peer review, priority claim or cryptographic security conclusion is implied.
