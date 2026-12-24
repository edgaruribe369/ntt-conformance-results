# The Privacy Cost of Selecting Post-Quantum Certificate Paths

**Edgar Uribe — research preprint, 24 December 2026**

[Read the paper](Anchor-Privacy.pdf)

A finite decision model of certificate compatibility and private selection. For a fixed catalogue and declared policy-incidence matrix, an exact fractional-cover certificate determines the highest achievable worst-profile selection success for any pure local differential privacy multiplier. When the eligibility outcome is also observable, a different transcript bound applies. Neither guarantee permits accepting a disallowed path.

On the historical Node.js source-bundle membership matrix, 98 of 166 fingerprints appear in all 92 retained release rows. Removing common candidate paths as a hypothetical migration stress case gives fractional cover 3/2, hence report-only optimal success 8/9 at multiplier four. Equal-weight cover randomization gives 36/61 on the same 68 labels. An explicit three-action/three-profile witness proves the complete modeled action-and-outcome transcript optimum is min(1,2δ), for every finite pure multiplicative factor. The data measure historical membership, not certificate validation or actual PQ client populations. A separate local OpenSSL fixture does perform 16 synthetic certificate validations using test roots and arithmetic checks on its resulting matrix.

## Reproduce locally

With Python 3.12, NumPy 2.3.5 and SciPy 1.17.0:

```sh
python -B test.py
python -B replay.py
python -B verify_witness.py
python -B fixture.py
sha256sum -c SHA256SUMS
```

The fixture uses OpenSSL 3.5.10 with ML-DSA support; temporary keys and test certificates are deleted when it exits. ECDSA signature DER lengths can change by a few bytes across reruns. Compare its validation matrix and exact computed probabilities, not the bytes. The exact witness checker uses only Python's standard library; the experimental LP solvers are numerical, and the fractional-cover primal and dual witnesses are checked with exact rational arithmetic. The paper's LaTeX source has its bibliography and proofs. Build using two pdflatex passes inside `paper/`.

The example calculations concern only a fixed abstract catalogue and specified observer. They are not a TLS extension implementation. All actual certificate paths remain subject to normal full validation, and neither signal-only privacy nor the stylized outcome bit represents an end-to-end handshake privacy claim. No live endpoints are contacted.

MIT applies to original code only. Publication text and attributed source data have separate terms. See `data/README.md` and `CITATION.cff`.
