# What Subset Minima Miss in Quantum Key Storage

Edgar Uribe · Working paper · 24 December 2026

[Preprint](Weighted-Refills.pdf) · [Source and bibliography](paper/main.tex) · [BibTeX](../papers/cite/Weighted-Refills.bib) · [RIS](../papers/cite/Weighted-Refills.ris) · [Local results](results.txt)

Two five-store systems can have the same minimum and maximum replenishment for every subset of stores and still require **539 versus 540 whole units** to guarantee three batches of 420. This synthetic example shows why the reserve cannot always be inferred from a complete table of subset extrema.

## What changes the decision?

For the particular table in Section 4, take the minimum over admissible receipts of the amount reaching store three plus twice the amount reaching store four. Evaluate the weighted sum within each receipt before taking a minimum. That extra value suffices for every divisible-service menu with the specified table. The result has not been established for arbitrary tables.

Theorem 3 gives a second result. For one convex menu no finite list of safe bounds on unused space attains the unrestricted optimum. The paper derives the exact cost for every list size and shows how to interpolate two vectors instead.

The [earlier inventory paper](../gap-reserve/) gives a sufficient condition under which the simpler calculation is exact. Section 10 here tests three such controls using channel weights from [Zhou et al., Table 3](https://doi.org/10.1364/PRJ.590895). The activation patterns, simultaneous eligibility and added modes are modeled. No live keys, field outage estimates or traffic observations are used.

## Reproduce offline

Use Python 3.10 or later with assertions enabled. Run from this directory. The first two commands use only the standard library. The third uses NumPy and SciPy. The reference run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

```sh
python -B verify.py
python -B control.py
python -B stockcheck.py
```

- `verify.py` checks the endpoint inequalities, 61 integer pairs, 2,196 parameter cases and 10,080 controller cases. The subsets in the output are ordered by size and then lexicographically. Store indices in the paper start at one.
- `control.py` checks 278 ordered pairs for the three rate-weighted controls.
- `stockcheck.py` solves inventory programs independently of the controller. It reconstructs rational primal and dual witnesses and checks them across 32 programs and 1,364 history nodes. Numerical residuals can vary with the solver build.

```python
from verify import P, Plan, theta, extra

for menu in (P, P + (extra(0),)):
    plan = Plan(theta(menu))
    print(sum(plan.cap), plan.x, plan.target(menu[0]))
```

The output totals are 898/5 and 5572/31 for divisible batches of 140. The target is a ceiling on free space after the next draw. The script checks the required profile and rejects other profiles. This is a research model with fixed assumptions.

To compile the preprint, run `pdflatex -halt-on-error main.tex` twice in `paper/` with the packages listed in the source and Latin Modern installed.

## Rights

The [MIT license](LICENSE) covers only original Python code. The paper and its LaTeX source are reserved to Edgar Uribe. The cited works and data retain their respective terms.
