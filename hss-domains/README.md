# How Many Signing Trees Must Survive a Site Loss?

**Edgar Uribe — Research preprint, December 24, 2026**

[Read the paper](HSS-Domains.pdf). This is an offline theorem and capacity-planning study of independently authorized HSS subordinate signing trees. It extends the earlier independent-device HSS reserve research to whole-site losses plus individual module losses, arbitrary disjoint fault domains, partially consumed signing capacity, per-module provisioning caps, and nested authority scopes.

## Contributions

- A closed-form minimum number of fresh trees for identical compound fault domains, proved by a balancing exchange argument.
- Exact integer dynamic programming for compound loss, and a compact mixed-integer formulation for heterogeneous modules and crossing laminar policy scopes. The formulation size is polynomial in the hardware size and declared failure budgets; general integer optimization is not claimed polynomial-time.
- Exact capped residual-capacity allocation for site-only outages.
- A constructive exact recursion for fresh geographically replicated nested scopes under whole-site failures.

The 480-job replay uses factual public release-asset counts as hypothetical workload sizes. In one compound contract, the exact reserve requires 20 new roots instead of 24 under the **stronger** arbitrary-nine-module-loss contract. A replicated-scope case requires 20 instead of 29 under same-contract per-class dedication. On a 12-site, 96-module illustrative geometry, the compact model has 756 variables and 1,093 inequalities, whereas direct enumeration would involve 104,384,280 maximal outage scenarios; this is a representation-size comparison, not a solver-runtime result. All resource savings are modeled. The optional local stateful signature control was actually measured on a public reference demo, not on a distributed HSM installation.

## Reproduction

The exact reserve formulas and certificate checker use Python 3 standard libraries only. The compact MILP and explicit oracle use NumPy 2.3.5 and SciPy 1.17.0. From this folder:

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python -B test.py
OPENBLAS_NUM_THREADS=1 python -B replay.py
```

The tests enumerate small outage families and candidate allocations, check least-majorization inequalities, and cross-check the compact MILP with a direct combinatorial oracle. Replay rewrites its four CSV tables; compare the reported objectives (numerical solvers may choose an equally optimal alternative allocation). The checked outputs are in `test-results.txt`, `replay-results.txt`, `symmetric.csv`, `replicated.csv`, `partial.csv`, `heterogeneous.csv`, and `state-results.txt`.

For an optional isolated local signature control, obtain and build `demo` from the [Cisco reference implementation at pinned revision](https://github.com/cisco/hash-sigs/tree/77688282cbfc0070f5355efeae8d2ea2f57b9168), then run:

```sh
python -B check_state.py /path/to/demo
```

The fixture uses disposable synthetic message files and keys and removes them with its temporary directory. It does not modify real signing state or test HSM outage behavior. The upstream demo entropy facility is unsuitable for production keys. Neither upstream source nor any key is included.

The paper can be rebuilt with two passes of `pdflatex` in `paper` using a standard TeX installation with Latin Modern, AMS, geometry, hyperref, fancyhdr, and booktabs. The bibliography is also supplied as BibTeX.

## Scope

The loss model is a fixed pre-service outage of at most f disjoint sites and at most g other modules, followed by static service of integer demand in laminar authorization scopes. The planner cannot establish real unused signing positions, authorize modules, clone/recover keys, or implement safe state updates. It assumes a conservative administrator-supplied residual inventory. See the paper for proofs and boundaries. [Data provenance](data/README.md).

MIT applies to original Python code only. The manuscript and imported factual metadata are separate from this license.
