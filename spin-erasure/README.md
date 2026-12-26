# Erasure Recovery and Marginal Purity in Seven-Qubit Spin-Flip Codes

**Edgar Uribe** · December 26, 2026 · Research preprint

[Read the PDF](paper/Spin-Erasure.pdf) · [Proofs and LaTeX](paper/main.tex) · [References](paper/references.bib) · [BibTeX](Spin-Erasure.bib)

## What happens if one qubit disappears?

Encode logical zero in a seven-qubit state and logical one in its time reverse. Suppose we know which qubit was lost. How well can a decoder recover the logical qubit from the remaining six, including its entanglement with a reference?

The answer depends on how mixed the three-qubit pieces of logical zero are. Let $\pi$ be their mean purity across all 35 triples. For $19/140\le\pi\le 3/20$, the optimal worst-location entanglement fidelity in this class is

$$F_{\rm opt} = \frac{1+\sqrt{10\pi-1/2}}{2}.$$

The same optimum holds for uniformly random flagged loss. The paper proves an upper bound, characterizes equality and constructs states and decoders attaining it throughout the interval. At $\pi=19/140$, the optimum is about 0.96291. At $3/20$ recovery is perfect. These are ideal channel calculations. Fidelity quantifies preservation of a quantum state and its correlations.

**Why the choice of encoding matters.** Section 6 gives an example with a different logical partner that permits perfect recovery at $19/140$. The tradeoff applies to spin-flip encodings. It does not bound every seven-qubit code.

## Where finite arithmetic enters

The binary Hamming support has a sharp maximum equal-site squared spin overlap of $1/8$ under the two-uniform constraint. The most demanding endpoint needs $1/7$. A Walsh-transform argument excludes that support, and a counting proof requires at least 24 words in aligned coordinates. A 32-word construction works. The minimum in this range remains open.

## Reproduce

From this directory run the following with Python 3.10+ and NumPy. The reference environment used Python 3.12.16 and NumPy 2.3.5. Check hashes before rebuilding.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

- [audit.py](audit.py) constructs 114 seeds at 113 grid values, checks 7,182 subsystem reductions and verifies 798 location-specific recovery channels by direct Kraus operations and Choi matrices.
- [verify.py](verify.py) checks the converse including its variance term, Pauli-channel decoding, exact shadow identities and Fano-plane pairings.
- [support.py](support.py) adds the sharp Hamming example at $p=1/8$, integer coefficient checks for the Walsh proof and the independent-partner example.
- [test.sh](test.sh) runs all three locally. There are no external data downloads, paid services or hardware measurements.

Run `sh paper/build.sh` with pdfLaTeX, BibTeX and the packages listed in the source to rebuild the manuscript. PDF timestamps can affect the rebuilt hash.

The [MIT license](LICENSE) covers original code only. See [CITATION.cff](CITATION.cff) for attribution.
