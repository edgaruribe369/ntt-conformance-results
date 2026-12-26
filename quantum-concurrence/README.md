# Entanglement Budgets and Noisy References in Flagged Qubit Simulation

**Edgar Uribe** · Research preprint · December 26, 2026

[Paper and proofs](paper/Concurrence.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [Cite](Concurrence.bib) · [Earlier public-flag paper](../quantum-flags/)

A qubit travels along a randomly selected path. The device returns the qubit and tells us which path it took. Could a source that never sees the input reproduce both outputs? The tester has to prepare one probe before learning the path. A smaller error means the device is easier to simulate in this experiment.

## What changes when resources are limited?

Let $c$ bound the initial two-qubit concurrence, from zero for a product probe to one for an available Bell probe. Let $\epsilon$ bound the total variation distance between the true and simulated path distributions. With ideal reference storage, the largest reduction in worst-case trace distance over all such qubit devices satisfies

$$
\frac{\min(\epsilon,c^2)}{24}\ \le\ W_c(\epsilon)\ \le\ \min(\epsilon/2,c^2).
$$

- For every fixed positive cap the initial slope is exactly one half. The maximizing device can change as the budget shrinks.
- At $\epsilon=c^2/4$ the best isotropic gain is at most of order $c^4$ as $c$ tends to zero. An explicit three-path Pauli channel achieves order $c^2$.
- With depolarizing noise on the reference, the best probe can sit strictly inside the allowed interval. The two-path optimization in Section 6 also shows why a separate best input for each path can overstate the error.

### A ranking that depends on the probe

Take the two devices in Section 5, cap 0.75 and memory visibility 0.90. For each row we evaluate B at its optimal transfer. The best allowed probe for A is at the cap.

| Allowed test at B | Flag budget | Error A | Error B | Smaller error |
|---|---:|---:|---:|---|
| Product or cap | 0.15 | 0.25034684 | 0.25000000 | B |
| All allowed probes | 0.15 | 0.25034684 | 0.25091954 | A |
| All allowed probes | 0.16 | 0.25034684 | 0.25031981 | B |

At 0.15 the decisive probe has concurrence $\sqrt{584/2171}$. Figure 2 shows the entire curve. The final gap is small. Section 7 derives a sufficient tolerance on visibility and flag budget. These are calculations for one use of specified channels. There are no hardware measurements or claims about secrecy rates.

## Reproduce the calculations

Run from this directory. Tested on Python 3.12.16 with NumPy 2.3.5 and SciPy 1.17.0. The checks run locally and require no credentials, network or data downloads in a prepared environment.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

The runner compares each program's output against its adjacent text file and regenerates both figure sources in a temporary directory. Run individual scripts with `python3 -B` for details. Floating point and solver behavior can vary by platform. The paper supplies analytic proofs.

| Program | Purpose |
|---|---|
| [envelope.py](envelope.py) | Allocation derivatives and direct searches for depolarizing branches |
| [axial.py](axial.py) | Alternative probes and laws for three directional branches |
| [quadratic.py](quadratic.py) | Matrix inequalities and common probe orientations across flags |
| [joint.py](joint.py) | Uniform lower construction and exact rational checks for the noisy ordering |
| [witness.py](witness.py) | Spin-flipped measurement pairs for channels with energy loss |
| [memory.py](memory.py) | Direct two-qubit trace norms, noisy optimization and full-cap formula |
| [shared.py](shared.py) | Rational checks for a shared-probe error of 0.30 versus 0.31 under separate optimization |

For the ideal-reference measurement in Section 4, prepare a known probe or its spin-flipped partner with equal probabilities. Read the flag, measure the signal and reference separately, and multiply the signs. Any common input-independent replacement source gives mean zero. With trusted settings frozen in advance, independent identically distributed trials and all outcomes counted, an illustrative 7,500 positive scores in 10,000 trials gives a 95% one-sided lower bound of 0.23776 on the error. Calculate it with

```sh
python3 -B -c 'from witness import lower; print(lower(7500, 10000, alpha=0.05))'
```

To rebuild the PDF, run `sh paper/build.sh` with pdfLaTeX, BibTeX and the packages listed in [main.tex](paper/main.tex), including pict2e. The script regenerates the vector plots with [figures.py](figures.py). A rebuilt PDF may have different timestamps and checksums.

The [MIT license](LICENSE) applies only to original software. The manuscript, figures and reference outputs are excluded. Cite the paper using [BibTeX](Concurrence.bib) or [CITATION.cff](CITATION.cff).
