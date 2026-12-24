# Before the First Receipt: Exact Viability Envelopes for Quantum Key Relay

**Edgar Uribe · Research preprint · 24 December 2026**

[Read the paper](Viability-Envelopes.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [Citation](CITATION.cff)

This offline planner compiles a finite catalogue of two-route, trusted-relay
QKD inventory histories and declared observations into exact lower stock
thresholds and cross-route pair thresholds. It permits arbitrary initial
stock, shared links, split limits, and protected post-service inventory
floors, and distinguishes buying more storage from obtaining more usable
matched key stock. It never handles key material or queries a network.

- Exact quadratic-in-hidden-prefix backward updates replace the previous graph
  solver. Reusable root queries need at most L + L_A L_B envelope inequalities
  regardless of scenario count or horizon.
- On 1,024-leaf constructed fully observed trees, the generic exact feasibility
  oracle ran 7.22x and 4.56x slower in two local timing runs. Including input
  compilation, speedups were 4.27x and 3.87x. The new method does not always win.
- 1,782 modeled analyses use 341 published monthly rate observations; at fixed
  one-opening-demand stock per link, 77/198 fully observed and 94/198 blind
  cases cannot be rescued by installing more storage. Rates are measured; the
  service workloads, receipt counts, stocks, delays and route pairings are not.
- The model is strictly two-route and finite-catalogue. It proves stock
  feasibility, not QKD secrecy, physical security, production throughput or
  policy enforcement.

## Reproduce locally

Requires Python 3.10+ and SciPy for the independent LP controls. Tested using
Python 3.12.16, SciPy 1.17.0, Linux x86-64, AMD EPYC 9V74. No GitHub Actions or
external systems are required.

    python -B test.py
    python -B make_witness.py > regenerated-witness.json
    python -B verify_witness.py regenerated-witness.json
    python -B model.py > regenerated-results.csv
    python -B model.py --summary regenerated-results.csv
    python -B model.py --lp regenerated-results.csv
    python -B benchmark.py > regenerated-timings.csv
    sha256sum -c SHA256SUMS

Deterministic CSV/witness files should reproduce bit-for-bit; timings vary by
host and load. The two complete recorded timing passes are timings.csv and
timings-repeat.csv. Both include median process CPU and wall times, five
reps per function. Rebuilding the paper requires pdflatex twice on paper/main.tex
(the bibliography is embedded in the TeX and also provided separately).
 
## Small programmatic example

    from envelope import Step, compile, observe, prepare, query
    scenarios = [[Step(2, (0, 0))]]
    p = compile(scenarios, observe(scenarios), 'AB')
    table = prepare(p, [3, 3])
    assert not query(table, [0, 1]).feasible
    assert query(table, [1, 1], recover=True).feasible

The model is planning research, not a hardened production service. The
prepared object is mutable Python state: do not mutate the inputs or tables
between queries. Protect operational inventory counts and verify the declared
scenario catalogue separately. See the paper for mathematical assumptions and
scope.

## Third-party inputs and original code

MIT applies only to the original source code including the previous study's
original reference code. It does not extend to the paper, citations, or
attributed factual data. See data/README.md and reference/README.md.
