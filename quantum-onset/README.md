# When Weak Entanglement Changes Flagged Channel Simulation

**Edgar Uribe** · Research preprint · December 26, 2026

[Paper and proofs](paper/Onset.pdf) · [Source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Onset.bib) · [Previous qubit study](../quantum-concurrence/)

A signal travels along a random path. A device reports both the path and the final quantum state. A simulator ignores the input. How much closer can it get by changing the path probabilities?

The tester prepares one signal and a retained reference before learning the path. The error is the smallest worst-case trace distance the simulator can achieve. **Gain** is how much the error falls when the simulator can change the path distribution by at most $\epsilon$ in total variation. We cap the initial pure-state I-concurrence at $c$ and keep the reference noiseless.

## A third signal level changes the order

At $c=\epsilon=0.01$, a particular three-level device has gain **above 0.0003907**. Every two-level device in this model has gain at most **0.0001**. Both can use a two-level reference. The three-level example has zero gain with product probes, so its separation cannot be explained by the product baseline.

The gap is small in absolute units. These numbers compare reductions in simulation error. They do not establish a throughput advantage. Section 3.3 gives the states, effects, arithmetic and a sampling bound. The example requires a joint measurement, calibrated channels and fresh independent trials. All results are analytic or numerical. No physical device was tested.

| Question | Result | Where to look |
|---|---|---|
| What creates a linear response? | An optimal product test must have a fractional effect that couples to the additional reference levels. A variational formula gives the derivative. | [Section 2](paper/response.tex) |
| How does dimension matter? | The largest extra gain above each device's own product baseline has order $\min(c,\epsilon)$ starting at dimension three. The two-level order is $\min(c^2,\epsilon)$. | [Section 3](paper/linear.tex) |
| When do extra reference levels help? | In the two-path example the first-order coefficient grows as the square root of $\min(d-2,k-1)$ for signal dimension $d$ and reference dimension $k$. | [Figure 1](paper/crossover.tex) |
| What is the sharp qubit constant? | For each fixed positive budget the supremal gain divided by $c^2$ tends to $1/4+\min(\epsilon,1/2)/8$. At zero budget the gain is zero. | [Section 4](paper/sharp.tex) |
| What already happens without entanglement? | For three-level outputs the optimal initial budget slope is $5/12$, exceeding the commuting-output slope $1/3$. | [Section 5](paper/product.tex) and [construction](paper/simplex.tex) |

The supremum in Section 4 permits the device to vary with the cap. The coefficient for the specified higher-dimensional example is not claimed optimal over all devices.

## Reproduce the checks

The scripts require Python and NumPy. Tested with Python 3.12.16 and NumPy 2.3.5. From this directory in a prepared local environment, run

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

The test runner compares each script against its adjacent text file, then regenerates the two vector plot sources in a temporary directory. It uses no network or hosted runners. Fixed seeds and numerical tolerances are in the scripts. Platform differences can affect floating-point comparisons. The analytic claims rely on the proofs.

- [response.py](response.py) checks the effect extension, Gram matrix and local approximation using explicit channels.
- [orthogonal.py](orthogonal.py) uses Kraus matrices and direct trace norms. Its printed slopes evaluate prescribed probes.
- [qutrit.py](qutrit.py) enumerates all 48 signed permutations, checks replacement scores, proves the decimal gap by rational arithmetic and tests the finite upper bound.
- [sharp.py](sharp.py) tests the four common tilts, spectral expansion and four-branch construction.
- [simplex.py](simplex.py) tests the support inequality, equality cases and two saddle points.
- [figures.py](figures.py) generates the formulas plotted in the PDF.

Run `sh paper/build.sh` to regenerate both figures and build the paper with pdfLaTeX, BibTeX and the packages in [main.tex](paper/main.tex), including pict2e. Check the distributed digests before rebuilding. PDF timestamps and toolchain details can change rebuilt bytes.

[MIT](LICENSE) applies only to original software. The manuscript, figures and output tables are excluded. Cite the preprint via [Onset.bib](Onset.bib) or [CITATION.cff](CITATION.cff).
