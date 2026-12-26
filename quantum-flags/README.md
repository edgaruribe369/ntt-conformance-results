# How Much Can Reweighting a Public Flag Change Quantum Channel Privacy?

**Edgar Uribe** · Research preprint · 26 December 2026

[Read the paper](paper/Public-Flags.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Public-Flags.bib) · [Citation metadata](CITATION.cff)

A device can reveal a setting while keeping that setting statistically independent of its input. To measure how much the output still depends on the input, compare the device with a source that ignores the input. Does that source have to reproduce the frequencies of the settings exactly?

Consider a device that sends a qubit intact a quarter of the time. Otherwise it applies one of three nonidentity Pauli operations at random. It reports which branch it used. With a retained Bell partner the best matching source has error 3/8. A source that always reports the second branch achieves 1/4. A second device has error 5/16 under both rules and beats the first device in each individual branch. Choosing the simulation rule can therefore change which device looks better.

## Results and boundaries

Errors are in half diamond norm. Gain means matched error minus optimized error. The budget is total variation distance between the two flag distributions.

| Question | Result | Paper |
| --- | --- | --- |
| How large can the gain be for arbitrary channels? | Sharp supremum determined by subset masses of the flag law. At a 10% budget the supremum across laws is 0.09. | §2 |
| What changes with finitely many orthogonal errors? | Exact polygon for Weyl mixtures, including when three flags are necessary. A finite support allocation solves prescribed laws. | §3 |
| What can a single qubit do? | Any qubit-to-qubit branches admit at most 1/8 gain and a 1/16 two-sided reversal margin. Both are attained. Without entanglement the gain is zero for every single-qubit input channel. | §4 |
| Can centering a channel change the answer? | A fixed measurement gives a strict lower bound above the best centered simulation even after optimizing the flag law. | §4.1 |
| How many measurement counts matter? | Three always suffice for the finite count extremum. With bias 2/3 and budget 1/10, the best three-count gain is 23/720 versus 1/40 with two. | §5.1 |
| What survives in the weak limit? | Two counts suffice asymptotically. The sharp ceiling is about 0.09814708 with fixed strength before the outer supremum. | §§5.2–5.3 |
| Can the ranking reverse twice? | At a 0.063 budget the ordering changes twice between true three-count probabilities 0.40 and 0.83. The gaps are small. | §6 |

This extends the [previous repeated-measurement paper](../quantum-resonance/) beyond its matched and unrestricted count comparisons. Each result assumes an input-independent flag and specified ideal channels. The numbers come from proofs and local mathematical calculations. There are no device measurements, field data, key-rate estimates or external peer-review claims. Earlier work already treats flag weights, Pauli discrimination and qubit normal forms. The paper identifies the questions addressed here without a claim of historical priority.

## Reproduce locally

Use Python 3.12 with NumPy, SciPy and mpmath. The checked environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. Use an environment with these packages already installed. From this directory run

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

The test runner uses a POSIX shell, mktemp and diff, requires no network, and compares results with the committed files. The small rational and algebraic checks use exact arithmetic. The floating-point checks are numerical diagnostics. Their tolerances are in the scripts. The LP checks use SciPy's HiGHS interface. For the weak-limit table, the two finite estimates bound a finite optimum in exact arithmetic and need not bracket the asymptote.

| File | Independent check or calculation |
| --- | --- |
| [checks.py](checks.py) | 1,520 cyclic cases, matrix witness, five rational intervals and high-precision ceiling table |
| [weyl_lp.py](weyl_lp.py) | Linear programs, explicit Bell matrices, fixed-law search and reversal margins |
| [affine.py](affine.py) | Random Kraus channels, signed singular values, Bell probabilities, and an additional damping example |
| [three.py](three.py) | Full rational budget curves for the one-label, three-measurement theorem |
| [count_budget.py](count_budget.py) | Algebraic certificates and 198 exact hinge comparisons for the four-qubit example |
| [count_lp.py](count_lp.py) | Independent 344-variable primal program with 13 numerical comparisons |
| [weak.py](weak.py) | Projective cases and binomial calculations through 102,400 measurements per modeled count |
| [curves.py](curves.py), [phases.py](phases.py) | Regenerate the two vector figures |

To rebuild the PDF run `sh paper/build.sh` with pdfLaTeX, BibTeX and the packages listed in [main.tex](paper/main.tex), including pict2e. The script regenerates the vector figures. The manifest covers the distributed files before rebuilding. PDF metadata, toolchain and fonts can affect the rebuilt bytes.

## Citation and use

Please cite the [preprint](Public-Flags.bib) and record the Git commit used for any reproduction. The [MIT license](LICENSE) covers only the original software. The manuscript, figures and result tables are outside that license. Third-party software retains its own terms.
