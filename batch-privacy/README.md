# One Privacy Budget for Many Certificate Decisions

Edgar Uribe · research preprint · 24 December 2026

[Paper](Batch-Privacy.pdf) · [Full proofs and source](paper/main.tex)

**Question.** For an already-linked, fixed batch of decisions governed by one private policy, what is the highest worst-profile probability that every selected certificate candidate is eligible when the complete tuple of labels must satisfy a single pure local privacy constraint and an additive price cap?

The exact planner reduces the Cartesian product to maximal feasible profile subsets. A fractional-cover certificate yields the entire success curve; a weighted Holder inequality bounds all conditionally independent selection mechanisms under the same global privacy condition. At multiplier 4, repeating a hypothetical nonuniversal portfolio constructed from historical Node.js or Python source-bundle membership yields joint score 8/9; for eight decisions the certified independent upper estimate is 0.095684, for 16 approximately 0.003785. This is an offline modeled probability, not a measured network success rate. The rare-event all-success objective and fixed observer are essential. 709 of 1,152 heterogeneous hypothetical price-budget cases exhibit a rationally certified strict gap. The local OpenSSL test actually verifies 36 issued-certificate/policy decisions (27 positive and nine expected negative) and measures leaf DER costs.

**Scope.** The observer sees labels, not acceptance or the full handshake. No linkability claim. Do not retain cross-session state to correlate connections intended to be unlinked. Full certificate verification and policy remain mandatory. The source snapshots are not actual server portfolios or deployed client acceptance. We do not propose modifying TLS, generating a new cryptographic primitive, using unapproved certificates or interpreting the model as an end-to-end guarantee.

## Reproduce

Python 3.12 with NumPy 2.3.5 and SciPy 1.17.0; OpenSSL 3.5.10 (ML-DSA support) for the disposable fixture. From this project directory, run with assertions enabled:

    python -B test.py
    python -B replay.py | cmp replay.json -
    python -B verify_fixed.py
    python -B fixture.py
    sha256sum -c SHA256SUMS

The fixture is generated separately, not used as randomized replay input. Its small ECDSA DER length and budget differences can vary by a few bytes; evaluate exact results on that rerun's matrix rather than expect byte identity. The deterministic replay uses fixed hypothetical price tiers.

The source-extraction command is:

    python -B data/extract.py /path/to/pinned/release-clocks | cmp data/release-membership.json -

See data/README.md for provenance and exact public commit. The single-file LaTeX paper includes its bibliography. Compile paper/main.tex twice with standard TeX Live (Latin Modern, amsmath, amsthm, booktabs, geometry, xcolor, fancyhdr, hyperref). PDF metadata can vary.

- batch.py: exact budget compilation (dense subset-transform and sparse dominance), exact rational primal/dual certificates and privacy channel construction, independent bounds and budget inversion.
- oracle.py: direct Cartesian enumeration and independent channel LP.
- test.py: 2,452 enumeration comparisons, 840 raw LDP LPs, 240 budget controls, 192 tight family controls, 300 product channels.
- replay.py and replay.json: 1,152 hypothetical budget cases, exact 24 fixed-roster points and rational proof witnesses, four larger cross-checks.
- verify_fixed.py: standard-library-only exact witness checker.
- fixture.py and fixture.json: local issued leaf certificate validation and measured byte prices, exact computed frontier.
- data/: pinned derived membership data and provenance.

MIT applies to original code only. Manuscript and third-party-source observations are outside that grant. Please cite this preprint and specify its repository revision.
