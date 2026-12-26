# Coherence after Correlated Quantum Erasures

**Edgar Uribe · Research preprint · December 26, 2026**

[Paper](paper/Correlated-Erasure.pdf) · [Source](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Correlated-Erasure.bib) · [CITATION.cff](CITATION.cff) · [Test runner](test.sh)

Five sites store a qubit. Exactly two survive. Each individual site has a 40% chance of surviving. Does it matter which pairs can arrive together?

**Yes.** When all ten pairs are equally likely, the best mean coherence amplitude is 0.632456. When only neighboring pairs on a ring are equally likely, the supremum over finite site dimensions is 0.668740. The only change is the joint distribution of the survivor labels.

The receiver learns which sites survived and can measure them jointly. It must reconstruct one designated basis state exactly. The score measures how much of the input off-diagonal amplitude it can also keep. The score does not give a probability of perfect qubit recovery or a communication rate.

## Results

| Survivor patterns | Result |
|---|---|
| Arbitrary family | A semidefinite program gives the unrestricted supremum. One finite code approaches any target in the graph region simultaneously on all masks. |
| Connected subtrees, including intervals | A single excitation with suitably chosen site weights can match or exceed every code on every mask, using a qubit per site. |
| Uniform neighboring pairs on an even ring | One qubit per site attains the unrestricted ceiling. |
| Uniform neighboring pairs on an odd ring of length at least five | Qubits fall strictly short of the unrestricted ceiling. The exact qubit optimum remains open. |
| Five-site ring | An explicit 14-level encoding gives 0.6346825463, about 0.35% above the best weighted single excitation. It has not been shown to beat every qubit encoding. |

[Section 5](paper/five.tex) gives the small integer transfer matrix, an exact certificate and a two-setting interference measurement. [Section 6](paper/penalty.tex) bounds what can change if we relax the anchor constraint. The earlier [independent-erasure paper](../quantum-memory/paper/Memory.pdf) relates the observable to a weakly entangled channel test.

The graph method builds on earlier results for probabilistic exact recovery. This paper addresses a different decoder objective. It gives a direct construction from finite, coherently encoded probability distributions and a restriction specific to qubit carriers. The introduction discusses the closest December 2026 preprint. No priority or peer-review claim is made.

## Run locally

Tested with Python 3.12.16 and NumPy 2.3.5. With NumPy installed the tests run offline from this directory.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

The script compares seeded runs with the included records and regenerates the figure in a temporary folder. For a fast standalone check of the five-site inequality use `python3 certificates.py` with the standard library alone.

| File | What it checks |
|---|---|
| [certificates.py](certificates.py) | Integer bounds on the 14-level code using 572 supported strings |
| [coherent.py](coherent.py) | Direct reduced operators on all five cuts, local conditional tests, spectra and finite Gaussian grids |
| [subtrees.py](subtrees.py) | Weighted covers against exact disjoint packings and state-level examples |
| [cycles.py](cycles.py) | Fourier identities and qubit anchor tests |
| [penalty.py](penalty.py) | Gram matrix corrections and the sharp penalty for disjoint masks |
| [figures.py](figures.py) | Vector figure generated from the stated transfer matrices |

Build the manuscript with `sh paper/build.sh` using pdfLaTeX, BibTeX and the packages in [main.tex](paper/main.tex), including pict2e. [SHA256SUMS](SHA256SUMS) records distributed files. PDF metadata may vary on rebuilding.

## Scope and citation

The examples are mathematical designs and local calculations. They use no external dataset. No measurements were performed on hardware. The large-alphabet construction can require substantial local dimension. It assumes the retained sites are noiseless and the loss pattern is reported correctly.

Please cite [Correlated-Erasure.bib](Correlated-Erasure.bib). The [MIT license](LICENSE) applies only to original Python and shell code. The manuscript, generated results and third-party works are excluded.
