# Causal Key-Relay Reserves with Tree-Local Difference Certificates

**Edgar Uribe · Research preprint · 24 December 2026**

[Read the paper](Causal-Relay.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [Citation metadata](CITATION.cff)

This offline planner studies two already-authorized trusted relay paths. Its
finite input consists of physical receipt histories and the messages observable
before each service decision. It provides an integral nonanticipative policy
at the smallest uniform increment of initially usable matched key stock
and store capacity, and a compact negative-walk proof at the previous integer.

- With full visibility, tree-local difference feasibility has linear arithmetic
  work in the prepared information tree for fixed link count. Coarser information
  may increase the local block sizes.
- Exact analytic families demonstrate reserve growth with observation delay and
  a strict gap between hindsight and causal choices.
- 198 branching modeled replays use 341 published monthly link-rate observations.
  Immediate receipt visibility reduces capacity relative to blind planning by
  a paired median 3.384% and maximum 40.286%. It strictly improves 134 cases.
- In a separate grid of 198 counterfactual route-attenuation cases, the paired
  median reduction is 50.213% at 50% attenuation and 60% modeled load, and
  58.739% at 100% attenuation and 60% modeled load. Zero attenuation ties.
- A generic whole-graph queue oracle was faster on feasible binary-tree
  benchmarks. The structured solver provides a parameterized worst-case
  arithmetic bound, constructive policy and compact lower-bound witness.

All capacity improvements are **modeled**, not measured inventory savings or
security results. The input measurements are monthly rates, not synchronized
receipt counts. Routes, service demand, receipt timing, delays and attenuations
are hypothetical. See the limitations in the paper, particularly initial
full inventory and preauthorized routes.

## Reproduction

From this directory, Python 3.12 with assertions enabled:

```sh
python -B test.py
python -B witness.py > reproduced-certificate.json
cmp reproduced-certificate.json certificate.json
python -B witness.py certificate.json
python -B replay.py > reproduced.csv
cmp reproduced.csv results.csv
python -B replay.py --summary results.csv
python -B replay.py --lp results.csv
python -B stress.py > reproduced-stress.csv
cmp reproduced-stress.csv stress.csv
python -B stress.py stress.csv
python -B benchmark.py > local-timings.csv
sha256sum -c SHA256SUMS
```

The exact planner, direct enumeration and main replay require only the standard
library. Test/cross-check LP controls additionally require NumPy 2.3.5 and SciPy
1.17.0 with HiGHS in the recorded environment. The benchmark is descriptive;
elapsed times will vary and should not be compared byte for byte. Results and
stress CSVs are deterministic. The witness script checks original arcs and shared
decisions through the physical recurrence. No network calls or key material are
required. The density and branching replay take a few minutes depending on CPU.

The original code is MIT-licensed. No MIT license is asserted over the paper
or the imported factual rate data. Data provenance and transformations are
documented in [data/README.md](data/README.md). Rebuild the PDF from
`paper/main.tex` with two passes of `pdflatex` using standard TeX Live
with Latin Modern and AMS packages. Bibliography entries are embedded in
the source and separately supplied as BibTeX for reuse.
