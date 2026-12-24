# From Fractional Plans to Whole Keys

**Edgar Uribe**, December 24, 2026 · research preprint

[Read the paper](Whole-Keys.pdf) · [BibTeX](../papers/cite/Whole-Keys.bib) · [RIS](../papers/cite/Whole-Keys.ris)

The theorem rounds a feasible fractional quantum-key relay policy to whole-unit
route allocations under the same observation contract. It gives separate
bounds for usable opening stock and installed capacity at each physical link.
Exclusive links require no added opening stock and at most the floor of the
harmonic number H_(m−1) storage units for an m-route menu. Common trunks
require neither addition. The one-slot bound is sharp by link membership.

The release contains full proofs, exact rational rounding, a fixed-policy
sizing verifier, independent LP/MILP and exhaustive controls, normalized
measurement inputs, and CPU timings for the rounding kernel. Scenario
contracts are hypothetical and use published rate data from two independent
sources. The paper reports both favorable and unfavorable rounding
comparisons. The results assume fixed authorized routes, a feasible
fractional policy, and the stated arrival-before-service inventory model.

## Reproduce

Tested with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The main rounding and
workload generators use the Python standard library. The solver, independent
tests and benchmark reference use NumPy and SciPy.

```sh
sha256sum -c SHA256SUMS
python -B test_workloads.py
python -B controls.py
python -B compare_implementation.py
python -B study.py > /tmp/whole-keys-replay.csv
python -B study.py /tmp/whole-keys-replay.csv
python -B benchmark.py
(cd paper && latexmk -pdf -halt-on-error main.tex)
```

`replay.csv` records the decisions and reserve requirements, and
`replay-summary.txt` gives the aggregation. The same tested solver versions
reproduced the replay and summary byte-for-byte. Alternative HiGHS builds may
return different feasible policies. Every returned witness is verified with
exact rational physical replay. Numerical infeasibility results in the
workload are labeled as solver results. The explicit integrality gaps have
symbolic proofs and exhaustive controls. Timing results will vary by system.

The code marked SPDX MIT is distributed under [MIT](LICENSE). The dataset
sources and terms are in [data/README.md](data/README.md). The manuscript
and source data are outside the code license.
