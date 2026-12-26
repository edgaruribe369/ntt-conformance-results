# Exact Symmetry Thresholds for Coherence Recovery on Qubit Rings

**Edgar Uribe** · Research preprint · 26 December 2026

[Read the paper](paper/Symmetry-Thresholds.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Symmetry-Thresholds.bib) · [Citation metadata](CITATION.cff)

## When should the signal break symmetry?

A ring stores a logical qubit. A uniformly random neighboring pair survives, and the decoder knows which pair. The logical zero is a W state, a single excitation spread equally over all sites. The decoder has to return that zero perfectly. We ask how much of the off-diagonal amplitude survives, optimizing the other codeword and the decoder.

The reference and the loss rule treat every site equally. Surprisingly, the optimal second codeword can be forced to treat sites differently. Symmetry here means that a one-site shift preserves the codeword up to an overall phase.

| Ring | Every optimal signal has this symmetry | No optimal signal has it |
|---|---|---|
| Even | 6 through 12 | 14 and above |
| Odd | 5 through 27 | 29 and above |

Theorem 3 gives this classification for every length of at least five. It completes the converse left open in [Coherence on Qubit Rings and the Arithmetic of Phase Closure](../quantum-five/paper/Five-Qubit.pdf). Beyond the thresholds, one strongly concave optimization suffices on even rings and at most two suffice on odd rings. Theorem 5 separately allows any translation-symmetric five-site reference and any signal. Its optimum is $\sqrt{2/5}$. The case in which both codewords can be asymmetric remains open.

## Try 35 sites

Run these commands from this folder.

```sh
python3 solver.py
python3 encoder.py 35 > phases.csv
```

The first command needs only standard Python. It certifies the values of the competing sign patterns in the reduced problem. At 35 sites the leading estimate is 30.45907 positive signs. Rounding gives 30, while the exact comparison favors 31. The difference in mean recovered amplitude is about $6.09\times10^{-8}$. This small difference matters for deciding which signal is optimal.

The second command requires NumPy. It exports one row per edge with the edge index, the phase increment in radians and the real and imaginary parts of the two diagonal phases. Section 6 gives the signal amplitudes, the pair decoder, and an observable that checks the predicted mean. The demonstration accepts lengths from 5 through 19,999. The exported phases are numerical approximations. The integer enclosures apply to the optimized branch values.

There are four exceptions to nearest-integer rounding among the 9,986 odd lengths checked from 29 through 19,999. They occur at 35, 249, 687 and 1,591. Theorem 4 and the density argument prove that infinitely many exceptions occur and their proportion tends to zero. The finite scan alone would establish neither fact.

## Reproduce the checks

Tested locally with Python 3.12.16, NumPy 2.3.5 and SymPy 1.14.0. The checks use mathematical inputs and simulated qubit states. There are no hardware results or external datasets. The direct correlation test assumes ideal preparation and decoding. The objective concerns one coherence amplitude and does not measure full recovery fidelity.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

| Script | What it checks |
|---|---|
| [comparisons.py](comparisons.py) | 94 finite rational comparisons and endpoints for the analytic estimates |
| [solver.py](solver.py) | Integer enclosures for 20,016 branches at 10,030 lengths, covering all odd lengths from 29 through 19,999 and even lengths from 14 through 100 |
| [diagonal.py](diagonal.py) | 1,216 local unitary tuples and 224 direct tensor calculations |
| [equal.py](equal.py) | 700 symbolic coefficient groups at the three five-site Fourier cosines |
| [equal_tensor.py](equal_tensor.py) | 100 tensor comparisons and 500 Fourier and correction checks |
| [encoder.py](encoder.py) | 65 sparse encodings and 95 direct density-matrix and Pauli correlation checks over all cuts from 5 through 14 sites |
| [figures.py](figures.py) | Regenerates both vector figures from the mathematical model |

The test runner compares the outputs to the accompanying text files and figure sources. To rebuild the PDF, install pdfLaTeX and BibTeX with the packages listed in [main.tex](paper/main.tex), including pict2e. Run `sh paper/build.sh`. Check the distributed files before rebuilding because the build writes the figures and PDF and TeX records creation times.

## Citation and terms

Edgar Uribe (2026). *Exact Symmetry Thresholds for Coherence Recovery on Qubit Rings*. Research preprint. [BibTeX](Symmetry-Thresholds.bib) · [RIS](../papers/cite/Symmetry-Thresholds.ris)

The [MIT license](LICENSE) applies only to the original software. The manuscript and figures are excluded.
