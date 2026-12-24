# The Cost of Unknown Refills in Parallel Quantum Key Stores

Edgar Uribe · Working paper · 24 December 2026

[Paper](Gap-Reserve.pdf) · [LaTeX source and references](paper/main.tex) · [Cite with BibTeX](../papers/cite/Gap-Reserve.bib) · [RIS](../papers/cite/Gap-Reserve.ris) · [Results](results.txt)

How much capacity is required when the amount arriving is known and its destination becomes known only after a batch is served? With four of five sources active and three refills, a budget of 1.25 batches clears an equal-rate model. Using published rates as weights raises the minimum to 1.259322 batches. The discrete model needs 1,260 whole units for batches of 1,000.

## Scope

Each request can use any eligible store, all stores begin full, and every refill equals one batch. Separate stores discard overflow. There are no transfers or expiry. Only the refill split varies. The foresight design sees the next receipt before serving the current batch. Both designs choose capacities before any observations.

Table 3 of [Zhou et al., Photonics Research (2026)](https://doi.org/10.1364/PRJ.590895) supplies the parallel-mode estimated secure key rates in kb/s. The input vector in tenths is `(769,768,883,756,775)` in order C34, C32, C30, C28, C26. The study used two transmitters and two receivers with reconfiguration. We model the full menu of active subsets of size 2, 3 or 4, with weights normalized within each subset. No concurrent five-channel trace or field outage observation is implied. All sequences are generated locally. No key material is needed.

## Verify from this folder

Use Python 3.10 or later with assertions enabled. The reference run used 3.12.16. These checks use only the standard library.

```sh
python -B reserve.py
python -B units.py
python -B checks.py
python -B uniform.py
```

The first two outputs together reproduce `results.txt`. Its decimal rows give the refill count, foresight capacity, causal capacity and percentage premium. The last three blocks give whole-unit capacity by refill count starting at zero. `certificates.json` stores exact rational knots, vectors and lower witnesses. A subset mask uses bit zero for C34. `whole.json` stores the rounded-menu curve and integer targets through the fixed point. Each proof is verified from the rates and inequalities in the paper.

Expected counts are 2,378 vertex words, 270 mixtures, 23,903 integer words, 5,257 small capacity splits and 48 rational programs. The tests check the share thresholds over horizons 0 through 99. The paper proves the unbounded-horizon statements.

```python
from reserve import curves
from units import fetch

curve = dict(curves())[4]
total, capacities = curve.online(3)
print(float(total), capacities)
print(float(curve.offline(3)[0]))
s, modes, totals, targets = next(row for row in fetch() if row[0] == 4)
print(totals[3], targets[3])
```

## Independent optimization and reconstruction

The following commands use NumPy 2.3.5 and SciPy 1.17.0 in the reference environment. They require no network access. The scenario program expands exponentially with the horizon. Limit it to four for the reported comparison.

```sh
python -B scenario.py 4
python -B construct.py > candidate.json
python -B construct_units.py > candidate-whole.json
```

The first command solves both stock-based programs, checks residuals and replays each policy. At four refills expect 1.190622054665410 with foresight and 1.268672516185244 without. The constructors search for witnesses. Compare output with the supplied JSON files. If a solver chooses alternate optimal vectors, test them with the first three commands above in a disposable copy using the original certificate filenames. The proof relies on exact verification.

For the paper run `pdflatex -halt-on-error main.tex` twice inside `paper/` with Latin Modern and the listed LaTeX packages installed.

## Rights

The [MIT license](LICENSE) applies only to original Python code in this folder. The manuscript and its source are reserved to Edgar Uribe. The cited studies and their data retain their respective terms.
