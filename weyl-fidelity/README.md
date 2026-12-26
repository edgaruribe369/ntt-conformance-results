# The Smallest Prime in Bell Fidelity Estimation

**A finite-sample minimax theorem for modular stabilizer measurements**  
Edgar Uribe · December 26, 2026 · Research preprint

[Paper and proofs](paper/Weyl-Fidelity.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [Cite](Weyl-Fidelity.bib) · [Reproduce](test.sh) · [Results](results.txt)

## How can four levels have two different answers?

Imagine sharing a four-level entangled pair. One lab can cycle through the four labels. A different setup can address each of two qubits and measure commuting products jointly. The target state has the same four terms in either description. The available measurements are different.

For a test that must always accept the ideal target and accept any state of fidelity at most 99% with probability at most 5%, the exact minimum copy counts are as follows.

| Registers on each side | Local dimension | Minimum identifying catalogue | Copies for the test |
|---|---:|---:|---:|
| One cyclic four-level register | 4 | 6 | 448 |
| Two qubits | 4 | 5 | 373 |
| One cyclic sixteen-level register | 16 | 24 | 448 |
| Two cyclic four-level registers | 16 | 20 | 373 |
| Four qubits | 16 | 17 | 317 |

The catalogue must permit exact fidelity identification in the limit of known probabilities. The copy count concerns a different question, a finite test with perfect completeness. The table gives mathematical limits under the paper's restrictions. No quantum hardware performance was measured.

## The mathematical result

Let each side hold m registers of d levels each, with independent copies of the same bipartite state. Alice measures one fresh copy at a time in an adaptively selected modular stabilizer basis. Bob may keep the corresponding systems and process them jointly. Let F be the overlap with the standard maximally entangled projector, and let q be the smallest prime divisor of d raised to power m.

For any bounded nonnegative loss on F, the optimal worst-case risk equals the risk of observing independent bits with success probability (1 + qF)/(q + 1). The proof gives a score from the additive orders of the measured differences. A family of Bell mixtures supported on prime torsion supplies the matching lower bound. Arbitrary bases for Alice and collective Alice measurements across copies are outside the model.

A separate theorem quantifies the uncertainty when whole classes of settings are unavailable. In the four-level example, two different pairs of states illustrate different consequences.

- **Maximum ambiguity.** Figure 1 gives states with fidelities 0 and 1/4 whose five remaining histograms agree exactly.
- **Entanglement status.** A separable state at 1/4 and an entangled state at 3/10 can also agree on all five retained settings, even if Bob keeps quantum memory. Section 6 gives a construction that works whenever Alice's stabilizer catalogue misses a frequency.

Ring tomography and several special cases of the reconstruction weights have prior art. Sections 1 and 7 trace these connections. The manuscript is a preprint and makes no claim of external peer review.

## Try the examples

Use Python 3.10 or newer from this directory.

```sh
python3 -B frames.py 4 1
python3 -B score.py 4 1
python3 -B score.py 4 2
python3 -B limits.py 4 1
python3 -B limits.py 2 2
python3 -B limits.py 6 1 --block 2 --epsilon 1/100 --alpha 1/20
```

[frames.py](frames.py) enumerates the catalogue for d and m. Each generator lists X exponents followed by Z exponents. The implementation is intended for small dimensions and supplies algebraic labels only. A hardware realization would need a calibrated joint measurement of each commuting frame.

[score.py](score.py) takes d followed by one difference per register. Choose a frame uniformly for each copy and label Bob's basis by the conjugates of Alice's vectors. Supply the full vector of character differences, accounting for common phase offsets. The mean signed score estimates fidelity. A negative individual score is valid. The second output is the probability for rounding the score to a bit. In dimension four differences 1 and 2 score −1/8 and −1/2.

[limits.py](limits.py) takes d, m and optional rational testing thresholds. The block parameter is the divisor b in Section 6. It defaults to d, meaning one missing setting. The printed copy count always assumes access to the full catalogue.

## Reproduce the checks

```sh
sha256sum -c SHA256SUMS
bash test.sh
FULL=1 bash test.sh
sh paper/build.sh
```

- Run the checksum check before rebuilding. The PDF can differ across TeX installations or build times.
- The default suite uses Bash, cmp and the Python standard library with assertions enabled. [verify.py](verify.py) regenerates [catalogue.txt](catalogue.txt). Independent exact checks cover [cyclic directions](validation/check_arithmetic.py), [higher-rank rings and nonfree subgroups](validation/check_ring.py) and [omitted settings](validation/check_blocks.py).
- FULL=1 adds SciPy linear programs and NumPy tests of [measurement operators](validation/dense.py), [conditional quantum memory](validation/memory.py), [joint bases](validation/rank_dense.py) and [separability witnesses](validation/witness.py). Run with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 for the recorded environment. Floating residuals can vary. All inputs come from finite mathematical constructions.
- Building the paper needs ReportLab (tested with 4.4.10), pdfLaTeX and BibTeX with AMS packages, geometry, graphicx, microtype, booktabs and hyperref. [Figure source](paper/figure.py) computes the plotted histograms.

The [MIT license](LICENSE) covers original code only. The paper, figures and result tables are excluded. Cited sources retain their respective terms.
