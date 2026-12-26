# Eight Rotations for Seven Bell Pairs

**Edgar Uribe** · Research preprint · December 26, 2026

[Read the PDF](paper/Eight-Rotations.pdf) · [LaTeX source](paper/main.tex) · [References](paper/references.bib) · [Cite in BibTeX](Eight-Rotations.bib)

## Can the two labs measure before exchanging outcomes?

Yes. For each fidelity cutoff $1/2 \le f < 1$, this paper constructs a local projective measurement that answers the question left by the [earlier seven-pair study](../seven-frame/). The two labs use shared randomness and measure in conjugate bases. They accept if their seven-bit labels agree. Neither lab needs the other's label to choose a measurement.

For seven independent identical inputs and perfect operations, the test accepts the target with certainty. Its worst false-acceptance probability is strictly lower than that of every perfectly complete one-way test whose first measurement consists of positive sums of stabilizer projectors. The second lab is unrestricted in that comparison.

The binary phase map gives a full orthonormal basis of 128 Pauli translates. Eight rotations tune the basis while leaving every one-qubit marginal maximally mixed. The explicit rule captures over 99.999% of the best **gain within this one-parameter family**. The absolute gain over the stabilizer benchmark is about $6.87\times10^{-9}$ at $f=0.70$ and $5.77\times10^{-11}$ at $f=0.90$. The proof establishes a separation of measurement classes. Noise could easily erase the gain.

## Reproduce locally

Use Python 3.10 or newer with assertions enabled. Only the circuit simulation requires NumPy. The reference run used Python 3.12.16 and NumPy 2.3.5. No external data, network service or quantum hardware is needed. From this directory, check the distributed files before rebuilding the PDF.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

- [rotations.py](rotations.py) evaluates Pauli expectations on graph labels. [check.py](check.py) separately expands the rotations and computes reduced purities in the computational basis. Both must reproduce [sectors.txt](sectors.txt).
- [direct.py](direct.py) verifies the polynomial coefficient certificates. [choice.py](choice.py) checks the optimizer bracket and comparisons with the earlier curves.
- [simulate.py](simulate.py) reads the generated gate subset and checks both measurement matrices against all 128 basis vectors at four cutoffs. This is a floating-point check of gate conventions. The small differences in risk follow from exact arithmetic.

## Generate the two analyzers

For the worked cutoff $f=0.70$, use [gates.py](gates.py) to write OpenQASM 2 files.

```sh
python3 gates.py 7/10 alice > alice.qasm
python3 gates.py 7/10 bob > bob.qasm
```

Each analyzer includes final readout, uses 48 two-qubit gates with unrestricted connectivity, and needs no ancilla. Supply the inputs, apply the independent bilateral randomizations in Section 2 **before** the analyzers, then compare the measured labels. The files alone omit those protocol steps. The simulator uses standard Pauli-axis rotations. A phase-gate implementation of RZ changes only a global phase.

## Rebuild and cite

Run `sh paper/build.sh` with pdfLaTeX, BibTeX and the packages listed in the source. PDF timestamps can change on rebuild. Citation metadata is available in [CITATION.cff](CITATION.cff). The [MIT license](LICENSE) applies only to original software. The manuscript and data are excluded.
