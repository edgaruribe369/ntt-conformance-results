# The Geometry of Private Certificate Decisions

**Edgar Uribe · 24 December 2026 · Research preprint**

[Paper (PDF)](Scope-Privacy.pdf) · [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) · [Citation](CITATION.cff)

## Contribution

A two-flow LP exactly maximizes all-slot eligible certificate decisions under a hard budget and a declared, overlapping family of isolated observation scopes. For a binary hypercube model, the path-of-pairs score is $E/(E+3)$, but all-pairs privacy has a different frontier: at perfect scope privacy it vanishes as order $1/h$; for fixed $E\ge 2$, it tends to $E^2/(E+2)^2$. The perfect pair moment result is established mathematics; the paper develops this certificate-planning formulation and the finite-multiplier analytical regime. The privacy relation is not joint privacy; all views must be combined whenever observers can share data.

### Results

- 30 randomized exact optimizer comparisons and 30 independent extracted distribution audits; 33 exact running-intersection checks; 63 exact perfect pair and 68 finite-multiplier formula cross-checks. 22 direct-orbit LP comparisons have exact certificates, 2 additional direct solves agree numerically.
- Local OpenSSL 3.5.10 credential fixture: 36 verification checks, 27 accept and 9 expected reject; real leaf DER prices drive modeled eligibility results. At the recorded 17,151 byte cap, $E=4$, scores were 8/9 (singletons), 16/19 (adjacent pairs), and 4/5 (joint).
- Public release-source replay: 127 releases, 32 paired modeled cases. 80 of 96 window solves certified exactly or proved zero; 16 numerical only. Scope contracts differ, and these are not measurements of TLS connection completion or user population.

## Reproduce

Python 3.12, NumPy 2.3.5, SciPy 1.17.0; OpenSSL 3.5.10 for the fixture. All commands are local; no network probes, trust-store changes, or compute services.

```sh
python -m pip install -r requirements.txt  # if needed, in your local environment
OPENBLAS_NUM_THREADS=1 python test.py
OPENBLAS_NUM_THREADS=1 python replay.py > reproduced-replay.json
OPENBLAS_NUM_THREADS=1 python fixture.py > reproduced-fixture.json
(cd paper && pdflatex main && bibtex main && pdflatex main && pdflatex main)
sha256sum -c SHA256SUMS
```

`replay.json` is archived model output. A numerical-only optimum has `exact: null`; a checked rational optimum has an exact fraction; a certified zero may include a cheaper-plan infeasibility witness. Floating-point solver outputs can vary between solver builds, but exact certificates must satisfy the original rational constraints. The fixture’s EC signature DER length can vary slightly; recomputed size breakpoints therefore need not equal the archived bytes exactly. See [provenance](data/README.md). The input membership table is reproducible from the three pinned public files using the supplied extractor.

`planner.flow(n, services, scopes, B, E, return_mechanism=True)` additionally extracts an exact sparse plan law when rational witnesses are available. A service is a list of tuples `(eligible_profile_bitmask, nonnegative_integer_cost)`; scopes are zero-based coordinate tuples. This is an offline mathematical optimizer, not a TLS implementation. Actual certificate validation, protocol requirements, trust policy, and observable failure/timing metadata remain outside the mechanism. Do not interpret selected labels as permission to accept invalid certificates.

## License

MIT applies to the original Python code only, including sources adapted from the prior project. The manuscript, factual data and third-party source materials are not relicensed; cite the research and upstream sources.
