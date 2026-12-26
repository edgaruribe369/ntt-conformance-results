# Coherence on Qubit Rings and the Arithmetic of Phase Closure

**Edgar Uribe** · Research preprint · 26 December 2026

[Read the paper](paper/Five-Qubit.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Five-Qubit.bib) · [Citation metadata](CITATION.cff)

Imagine storing a weak quantum signal on a ring. Only two neighboring qubits survive, and the receiver learns which two. The memory must return one chosen reference state exactly. How much of the signal's off-diagonal amplitude can still be read?

With a uniform single excitation as reference, the best signal can break the rotational symmetry of the memory. For **every even length from 14 and odd length from 29**, a construction with two runs of opposite phase increments beats every signal that repeats up to a phase under cyclic translation. These are sufficient lengths. At 14 sites the amplitude improves from about 0.36802813 to at least 0.36810518. The effect is small. It rules out a symmetry assumption often tempting in a search over encoders.

## Where to start

| Question | Result | Paper |
| --- | --- | --- |
| How much does the five-site W reference preserve? | Exactly 0.62540201446… versus 0.63245553203… for the vacuum. | Theorem 2, pp. 7–8 |
| Can support information alone mislead? | A relaxed value of 0.637521… drops to 0.629259… when one outside probability is restored. A different scalar balance recovers the exact answer. | Sections 3.1–3.3 |
| What changes on long rings? | A fourth-order correction has limit 32 along even lengths and limit set [32,40] along odd lengths. The rounding term comes from fitting phase increments onto a closed ring. | Theorem 6, pp. 12–13 |
| When does translation symmetry cost amplitude? | A closed expression for the best translation eigenvector and a rigorous comparison with a two-run construction. | Theorems 7–8, pp. 14–15 |
| How sensitive is the decoder to small errors? | The leading gain is 0.10418682666… times the square root of the allowed reference error probability. | Section 4 |
| Is the global five-qubit problem solved? | **Open.** A strict improvement needs rank two on every neighboring reference marginal. The remaining test uses five real angles, five local unitaries and a two-column matrix. | Theorems 1 and 14 |

These are mathematical results for ideal, flagged erasures. The figure data come from explicit formulas. No quantum hardware measurements were made. Page 23 gives a measurement protocol. This preprint follows [Coherence after Correlated Quantum Erasures](../quantum-correlated/).

## Reproduce locally

From this directory, with Python 3, NumPy and a POSIX shell, run

```sh
sh test.sh
sha256sum -c SHA256SUMS
```

The suite was run with Python 3.12.16 and NumPy 2.3.5 on Linux. It compares each program's output to the matching text file and regenerates both figures in a temporary directory. Floating-point output, especially the seeded search and extended precision trials, may vary with the linear algebra library or platform. The exact certificates use integer and rational arithmetic. No network calls or hardware access are required.

| Scripts | What they check |
| --- | --- |
| `ranks.py`, `symmetry.py`, `parity.py` | Mixed-rank charges, cyclic and stabilizer cases, direct overlap formulas |
| `uniform.py`, `weighted.py` | Fixed-anchor bounds, sharp witness and 9,375 exact positive-definiteness checks |
| `relax.py`, `moment.py`, `balance.py` | Full and reduced spectra, dual inequalities and explicit witnesses |
| `winding.py`, `arithmetic.py` | Phase closure and 1,995 signed trial evaluations through 2,000 sites |
| `eigen.py`, `threshold.py` | Translation sectors, the full 14-qubit example, 79 exact rational comparisons and the analytic tail constants |
| `leak.py` | 130 isometry checks over both optimal phase orientations, including the retuned code |
| `matrix.py`, `search.py` | Two-column reduction, constant-rank limits and a seeded lower-bound search |
| `figures.py` | Both vector figures in the paper |

For a quick check, run `python3 threshold.py`. The output gives certified margins on the scaled objective of Theorem 8. The script verifies the finite cases. The analytic proof handles every length from 100 onward. The larger-ring numerical trials exercise the constructions and do not establish optimality by themselves.

To rebuild the PDF, run `sh paper/build.sh` from this directory with pdfLaTeX, BibTeX, the AMS packages, geometry, booktabs, color, pict2e and hyperref installed. This replaces the local PDF and writes TeX build files. Check the distributed hashes before rebuilding, since PDF timestamps and TeX versions can change the bytes.

## Citation and terms

Please cite Edgar Uribe, *Coherence on Qubit Rings and the Arithmetic of Phase Closure* (2026), research preprint. The [MIT license](LICENSE) applies only to the original software. The manuscript, figures and data are excluded. See the bibliography for prior results and their sources.
