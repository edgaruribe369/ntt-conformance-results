# Weak Entanglement after Erasure in Flagged Channel Simulation

**Edgar Uribe · Research preprint · December 26, 2026**

[PDF](paper/Memory.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Memory.bib) · [Citation metadata](CITATION.cff) · [Checksums](SHA256SUMS)

Can a quantum memory still help with a measurement after losing the ability to reconstruct the input? Consider five carriers. If exactly two arrive, the five-qubit perfect code leaves those two with no logical information. Spreading a single excitation over all five retains an interference amplitude of $\sqrt{2/5}$ in the surviving pair.

## What the paper establishes

- **Dimension.** A channel announces a random path. An input-independent simulator can slightly change the path probabilities. The largest extra reduction in simulation error over the same device's product-probe gain has sharp linear coefficient $1/(2\sqrt2)$ from dimension eight. The coefficient is strictly smaller below eight for equal input and branch output dimensions. The exact coefficients for dimensions three to seven remain open.
- **Noisy reference.** For one logical qubit in a fixed memory, a support-restricted output coherence gives the exact multiplier on that coefficient from dimension eight. The limit takes the initial pure-state I-concurrence cap $c$ to zero with the variation budget $\epsilon/c\to\infty$.
- **Erasure.** For independently surviving carriers with common survival probability $t\le1/2$, the optimal multiplier is the mean of $\sqrt{J/n}$ for $J$ binomial with parameters $n,t$. The receiver knows the pattern and can measure the survivors jointly. For qubit carriers and $0<t\le1/2$ the vacuum and uniform single excitation are the unique maximizing ordered pair up to local unitaries. The approximation holds uniformly in blocklength.
- **Communication.** A separate comparison gives a sharp worst-case capacity guarantee from two statistics of the same ordered input pair. A third statistic gives a calibrated sufficient test that tolerates leakage. Section 7 distinguishes the comparison from earlier positivity criteria.

## Five carriers

| Per-carrier survival | Single excitation | Five-qubit perfect code |
|---|---:|---:|
| 25% | 0.42579552 | 0.10351562 |
| 50% | 0.68058519 | 0.50000000 |
| 75% | 0.85743488 | 0.89648438 |

These entries are modeled fractions of the ideal first-order response. They do not give recovery probabilities or communication rates. The 75% row only compares two codes. Section 8 specifies a separate calibration experiment. With independent ideal trials and 50% survival, 71 shots per code is the first equal shot count at which the probability of a tie or reversed ordering of the two sample means falls below 5%. This result applies to the stated scoring rule. There are no hardware measurements.

## Reproduction

Run the following from this directory with Python 3 and NumPy installed. Tested with Python 3.12.16 and NumPy 2.3.5. No downloads or network calls are required.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

The script runs all seven programs with assertions enabled, compares the outputs with the supplied text records and regenerates the vector figure in a temporary directory. The rational tests use integer arithmetic. Spectral examples use floating-point tolerances and seeded inputs. BLAS and NumPy versions can affect numerical details.

| Program | Check |
|---|---|
| [ceiling.py](ceiling.py) | Matched and shifted errors, coherence bound and finite rational certificate |
| [smaller.py](smaller.py) | Frame constructions below the dimension threshold |
| [memory.py](memory.py) | Noisy witnesses, four-phase averaging and coherent information |
| [erasure.py](erasure.py) | Stabilizers, patterns, disjoint-set projections and spectra |
| [robust.py](robust.py) | Penalties for finite and growing blocks |
| [recovery.py](recovery.py) | Aligned decoders and symmetric extensions |
| [shots.py](shots.py) | All pattern measurements and rational bounds on ordering probabilities |

Rebuild the PDF with `sh paper/build.sh` using pdfLaTeX, BibTeX, and the packages in [main.tex](paper/main.tex), including pict2e. [figures.py](figures.py) generates [survival.tex](paper/survival.tex). The checksum file identifies the distributed files. Rebuilding the PDF can change its metadata and hash.

## Scope and credit

This is a theoretical preprint. It builds on [When Weak Entanglement Changes Flagged Channel Simulation](../quantum-onset/paper/Onset.pdf). The paper identifies prior work on graph methods, recovery after erasure, optical encodings and quantum capacity. All examples use explicit mathematical inputs or local seeded simulations. No external datasets or proprietary hardware traces were used.

Please cite the preprint using [Memory.bib](Memory.bib). The [MIT license](LICENSE) covers the original Python and shell code only. It does not license the manuscript, generated results or third-party works.
