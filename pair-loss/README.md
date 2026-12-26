# When Two Qubits Disappear: Loss Geometry in Seven-Qubit Spin-Flip Codes

**Edgar Uribe** · Research preprint · December 26, 2026

[Read the paper](paper/Pair-Loss.pdf) · [Proofs and figure source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Pair-Loss.bib)

## Why measure pairs of losses?

Suppose a quantum memory reports which two of its seven qubits were lost. A decoder can sometimes learn more from the surviving five if the original encoding placed different kinds of logical information on sites that tend to fail together. Every single-site recovery score can be identical across two layouts. Double losses reveal the difference.

The [single-loss study](../spin-erasure/) fixed the mean purity of the encoded zero's three-qubit marginals. Here the two logical states are again related by time reversal. At the worked point, all seven single losses have the same optimal entanglement fidelity of 0.96771. The table shows the predicted overlap with the initial Bell pair **conditional on exactly two known losses**.

| Modeled physical losses | Grouped placement | Alternating placement |
|---|---:|---:|
| Uniform adjacent pair on a line | 0.92782 | 0.93301 |
| All pairs equally likely | 0.93034 | 0.93034 |
| Shifted six-pair example | 0.93301 | 0.92782 |

This is an ideal-channel calculation. If adjacent double losses account for 1% of cycles, the first improvement amounts to just 0.000052 per cycle assuming everything else stays unchanged. Additional routing noise could cost more. If the state constraint is optional, use exact erasure correction as the first benchmark. The zero-leakage control recovers perfectly in this model.

## Run the offline placement tool

[layout.py](layout.py) uses the Python standard library. The two CSVs in this repository are deterministic test fixtures. Run these commands from this directory.

```sh
python3 layout.py path.csv path.csv --cycles 60000
python3 layout.py path.csv shift.csv
```

The tool chooses among 35 assignments using the first file. It freezes that choice before using the second. Reusing the path fixture checks arithmetic only. For a lab study, use a separate evaluation period.

1. Supply a CSV for each period with header `i,j,count`. Use physical indices 0 through 6 with i < j, one nonnegative integer count per unique pair. Missing rows mean zero. Record exactly two flags in the same defined window. Exclude higher-order events from these counts.
2. Choose the phased Hamming strength `--p` between 0 and 1/8 inclusive. Default 1/8 corresponds to triple purity 11/80. This switch changes the model, not the hardware.
3. Read `chosen_code_bits_by_physical_site` from left to right. Element 0 is the zero-based code bit placed at physical site 0. Compare predicted scores against the fixed grouped assignment and the uniform random assignment average.
4. Use `--cycles` for the total number of evaluation cycles, including no-loss events. Use `--iid` only for independent, identically distributed held-out pair observations. Its interval covers pair sampling uncertainty alone. It cannot account for drift, incorrect flags, measurement error or remapping that changes the loss law.

The tool never connects to a device. Section 6 gives a laboratory protocol with controlled losses, retained reference, and joint XX, YY and ZZ measurements. Hardware validation remains open.

## Reproduce the mathematics

```sh
sha256sum -c SHA256SUMS
sh test.sh
sh paper/build.sh
```

Python 3.10+ and NumPy are needed for the simulations. The reference run used 3.12.16 and 2.3.5 respectively. Building the PDF requires pdfLaTeX, BibTeX and the packages in the source. Figure 1 uses LaTeX drawing commands inside the manuscript. Check hashes before rebuilding.

- [independent.py](independent.py) checks 4,473 recoveries against direct channel calculations. [audit.py](audit.py) is the unchanged seed code from the earlier study.
- [classes.py](classes.py) checks the phase classification in rational arithmetic. [validate.py](validate.py) checks the witnesses, inequality and placement tool. [results.txt](results.txt) records a reference run. Floating-point residuals can vary.
- The [MIT license](LICENSE) covers original software only. Paper and tables are excluded. See [CITATION.cff](CITATION.cff) for credit.
