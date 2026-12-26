# Arithmetic Resonance and the Limits of Moment Matching in Repeated Qubit Measurements

**Edgar Uribe** · Research preprint · December 26, 2026

[Paper](paper/Arithmetic-Resonance.pdf) · [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](Arithmetic-Resonance.bib) · [Tests](test.sh)

## Start with four qubits

A device measures either three or four qubits with equal probability and reports the count. How well can a source that ignores the input imitate its output, even when the tester has an entangled reference? We compare two measurements using half the diamond distance to the closest such source. Smaller values indicate a closer imitation.

| Rule | Device A | Device B | Closer |
|---|---:|---:|---|
| Three uses | 0.422148148 | 0.422995600 | A |
| Four uses | 0.500279012 | 0.504021906 | A |
| Simulator must reproduce count probabilities | 0.461213580 | 0.463508753 | A |
| Simulator can reweight the reported count | 0.459583951 | 0.457473770 | B |

The physical device and the information visible to the tester are unchanged between the last two rows. Only the simulator's constraints change. Use the matched rule when a protocol imposes the count probabilities. Use the joint rule when approximating the entire reported record by an arbitrary constant channel. Section 8 derives both rules and gives an explicit perturbation tolerance. The example matches second and fourth moments only. It was selected during a parameter search to demonstrate the effect.

Run `python3 small_counts.py` to reproduce the table using integer and rational bounds. See [the intervals](small_counts.txt). All experiments use mathematical models of ideal measurements. No physical device data or secret inputs were used.

## Main results

- **Theorem 1.** For every fixed number of matched moments from four onward, the supremum of the asymptotic scaled gap is 1/2 over fixed positive profiles. Zero-strength labels remove this bound on the level. The adjacent reversal margin still has a sharp bound of 1/2. The unscaled gap for a fixed pair is of order at most 1/n at the stated local strength scale.
- **Theorem 2.** A moving vector approaching a rational direction retains an explicit arithmetic term within a window of order 1/√n in normalized coordinates.
- **Theorem 3.** A moment-only predictor has optimal worst scaled error 1/4 in the fixed positive profile regime with at least four moments. At c = 1/√3 the fourth moment cancels from the smooth coefficient.
- **Theorem 4.** The count distribution enters differently when the simulator is allowed to reweight the count. The two sharp laws assume the stated joint parity and count limit. Fair parity alone can fail when the count offset and its parity are dependent.

Scale factors and the order of limits matter. A bound on the coefficient is not a finite-length guarantee. The extremal constructions can require very large lengths. The proofs build on the [channel reduction](../spin-privacy/), [parity law](../quantum-parity/) and [last-reversal analysis](../quantum-cutoff/). Section 1 distinguishes prior work in conditional tests and lattice asymptotics.

## Reproduce locally

Use a POSIX shell, Python 3.10 or newer and NumPy. The reference environment used Python 3.12.16 and NumPy 2.3.5 on Linux. Last digits may depend on long-double support.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

The test runner regenerates numerical tables in a temporary project subdirectory and compares them with the saved files. Integer certificates are compared as exact text. No network calls are needed.

| Entry point | What it verifies |
|---|---|
| [sharp.py](sharp.py) | Exact Lagrange weights and lower bounds for 4, 6, 10, 16 and 24 moments |
| [certify.py](certify.py) | [Integer bounds](CERT.md) for two consecutive reversals with and without recalibration |
| [jitter.py](jitter.py) | [Count uncertainty](jitter.txt) for one possible extra use |
| [small_counts.py](small_counts.py) | Exhaustive interval comparison on the common 1/16 grid |
| [check_finite.py](check_finite.py) | 45 exact word tests, 18 complete binomial comparisons and eight tail checks of [the finite solver](FINITE.md) |
| [profile.py](profile.py) | [30 predictions](predictions.csv) against direct binomial sums and six phase-average tests |
| [count_law.py](count_law.py) | [Numerical control](counts.csv) for the two count laws through 25,601 uses |
| [figure.py](figure.py) | Coordinates of the vector figure in the paper |

The count control uses one strength at c = 2. It weights offsets by a centered discrete Gaussian with width 0.4√n on integer offsets bounded in magnitude by √n log n. Even offsets have total probability 3/4 and odd offsets 1/4. The reference uses a binomial slope sweep and the predictions use the limiting formula. This is a numerical check of one family, separate from the rigorous small-count certificate.

To rebuild the PDF use pdfLaTeX, BibTeX, AMS packages, geometry, booktabs, color, hyperref and pict2e.

```sh
python3 figure.py > paper/phase.tex
sh paper/build.sh
```

[MIT](LICENSE) applies only to the original Python and shell code. The paper, its text and figures are outside that grant. Cited work retains its own terms.
