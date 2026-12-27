# Sharp Leakage Budgets for Bell Broadcast Fidelity

**Edgar Uribe · 27 December 2026**

[Preprint](paper/Bell-Leakage-Frontier.pdf) · [BibTeX](Bell-Leakage-Frontier.bib) · [RIS](Bell-Leakage-Frontier.ris)

The paper solves the mean and worst-receiver Bell fidelity of an ideal broadcast channel with independent return-error budgets for its two basis inputs. Two Dicke sectors suffice for any number of outputs. The same construction covers probabilities of any wrong output in a run, trace distance on the reference inputs, and worst-input entanglement fidelity under equal budgets.

With four outputs and a 5% return-error cap on each basis input at each receiver, the exact Bell optimum is 0.599721913. The proofs and tests characterize ideal channels. No hardware measurements enter the results.

## Reproduce

- Run `sh test.sh` with Python 3 and NumPy to verify the full Choi primal and dual certificates. See `test-results.txt` for a reference run.
- Run `sh paper/build.sh` with pdfLaTeX and BibTeX to build the PDF.
- Run `sha256sum -c SHA256SUMS` to verify the released files before rebuilding.

The MIT license applies to the original Python and shell code. The preprint and its LaTeX source are copyright © 2026 Edgar Uribe.
