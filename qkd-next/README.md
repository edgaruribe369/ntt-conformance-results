# Sparse Certificates for Two-Route Quantum Key Relay Under Receipt Uncertainty

**Edgar Uribe — 24 December 2026.**

An offline, integer certificate algorithm for reserving matched key-store inventory under a fixed demand and multiple complete receipt histories. Each service unit is assigned to one of two already-authorized routes, debiting all links along that route. Shared links are debited once. Exact graph feasibility and capacity certificates, not a QKD protocol, attack study, production network evaluation, or live network tool.

## Artifacts

- `paper/Sparse-Relay.pdf` and `paper/main.tex`: theorem, examples, related research and experimental limitations.
- `relay.py`: sparse graph, conditional queue relaxation, Bellman–Ford fallback, exact uniform capacity synthesis.
- `experiment.py`, `results.csv`, `summary.txt`: 198 hypothetical replay models driven by published monthly average QKD link-rate data. The table was transcribed with source attribution (see `data/README.md`).
- `test.py`, `checks.txt`: exhaustive integer enumeration and seeded checks.
- `examples.py`, `examples.json`: pooled-window, scenario-information and fractional capacity counterexamples.
- `crosscheck.py`, `independent.txt`: separately implemented dense interval LP reference, using numerical tolerance; exact certificate checks remain in the standard-library implementation.

The replay found a median paired modeled uniform capacity reduction of 31.446% relative to exact pointwise-minimum planning and 14.702% relative to an optimal constant split. No deployment or hardware-performance claim is made. The paths, demands, scenarios and service time units are hypothetical. A published rate of key generation is not an observed key receipt count; these results do not establish available field inventory, delivery guarantees, effective storage in bytes or security.

## Reproduce locally

From this directory, with Python 3:

```sh
python -B test.py
python -B examples.py
python -B experiment.py > replay.csv
cmp replay.csv results.csv
python -B experiment.py --summary results.csv
```

The complete experiment may take a minute or more depending on hardware. The independent dense mathematical oracle uses NumPy and SciPy and the HiGHS LP solver:

```sh
python -B crosscheck.py
```

Rebuild the PDF in `paper/` using a normal TeX Live installation:

```sh
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

The original Python code is licensed MIT; see `LICENSE`. The manuscript is separate and the attributed numeric source table is not released under MIT. No third-party manuscript or code is copied into this project. Citation metadata is provided in `CITATION.cff`.
