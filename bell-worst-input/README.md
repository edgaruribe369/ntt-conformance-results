# Exact Worst-Input Fidelity for Qubit Broadcasts

**Edgar Uribe · 27 December 2026**

[Preprint](paper/Worst-Input-Broadcast.pdf) · [BibTeX](Worst-Input-Broadcast.bib) · [RIS](Worst-Input-Broadcast.ris)

The paper gives a closed-form optimal broadcast code for separate basis-state return-error budgets. It maximizes the guarantee over every receiver and purified input, and minimizes the worst-receiver normalized diamond error. The solution uses two Dicke sectors. It applies to mean return error, a common cap at each receiver, and caps on any wrong output in a run.

For two receivers and exact return of logical zero, maximizing Bell fidelity gives a worst-input fidelity of 0.5. The worst-input encoder raises it to 2/3. The preprint also derives the retuning criterion and the second-order Bell-to-worst-input gap for scaled budgets.

## Reproduce

- Run `sh test.sh` with Python 3 and NumPy. The Choi tests verify full-basis primal and dual saturation and the normalized diamond-error bound. The scalar test checks the closed form independently. See `test-results.txt`.
- Run `sh paper/build.sh` with pdfLaTeX and BibTeX to build the paper.
- Run `sha256sum -c SHA256SUMS` to verify the released files before rebuilding.

The MIT license applies to original Python and shell code. The preprint and LaTeX source are copyright © 2026 Edgar Uribe. The results are analytic and simulated for ideal channels.
