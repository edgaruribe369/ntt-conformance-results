# How Many Approvals Survive Clock Uncertainty?

**Paper 22 · Edgar Uribe · 23 December 2026 · AI-assisted working paper pending author and independent review**

[Paper, 13 pages](main.pdf) · [LaTeX](main.tex) · [Two literature searches](PRIOR-WORK.md) · [Exact solver](quota.py) · [Evidence](evidence/observations.csv) · [Verifier](verify.py)

A signature can verify while the evidence leaves open whether an approver acted within an authorization window. A key rotation makes this distinction visible. Repeated keys from one principal count once. Each clock group has a single unknown correction within a stated distance of a common anchor.

The paper calculates the minimum and maximum number of distinct eligible principals, returns witnesses and finds where the decision can change. A second theorem gives the sharpest possible upper bound on the guaranteed count from a specified report of exclusion intervals and principal supports.

## Reproduce the decision on change 56

Use Python 3.11 or later with assertions enabled from this directory. The solver and offline checks need only the standard library.

```sh
python3 -B verify.py
python3 -B quota.py example.json --radius 1 --quota 8 --sweep
python3 -B quota.py example.json --radius 2 --quota 8
```

The first query gives a guaranteed count of at least eight and prints witnesses for both extrema at all candidate radii. The second gives six through eleven as the extrema. It exits 2 because the quota is unresolved. Only a guaranteed outcome exits 0 for a valid query. Read the JSON status to distinguish impossible, inconsistent and unresolved outcomes. A missing report or failed command provides no decision. This research tool cannot authorize a production action.

### Input contract

[example.json](example.json) is the trusted policy projection of one change. A real adapter would first have to validate the original signatures, message binding, identity mapping, clock evidence, policy version, complete receipt set and authorization history.

- `anchor` is the inclusive integer interval for a common correction.
- `domains` lists inclusive correction intervals for local groups indexed from zero. A local correction must be within the supplied radius of the anchor. Each correction stays constant within its group.
- Each `receipts` row contains group, principal, signed local stamp, first authorized tick and first unauthorized tick. A receipt qualifies if the stamp plus the group correction lies inside that half-open window. The decision counts each principal once across every group.
- `--quota` is a positive integer. The solver accepts at most ten principals that appear in multiple groups. Its running time grows exponentially in that number. Large domains alone need no tick-by-tick scan.

### Results with the same 192 generated changes

| Clock allowance in ticks | Guaranteed at eight | Unresolved | Impossible |
|---|---:|---:|---:|
| 0, all corrections equal | 45 | 147 | 0 |
| 1 | 20 | 172 | 0 |
| 2 | 10 | 182 | 0 |
| 3 | 5 | 187 | 0 |
| 4, all independent combinations feasible | 4 | 188 | 0 |

Using only the nominal stamps passes 120. Under the common uncertain correction, 75 of those 120 lack a guarantee. The sharp [report bound](summary_bound.py) can demonstrate a possible shortfall without resolving the full count. At radius one, using a retained interval per group identifies 109 of 172 possible shortfalls, compared with 71 using one point per group. A possible shortfall does not imply the quota is impossible.

[All 960 outcomes](results.csv) · [Seven hypothetical quotas](thresholds.csv) · [Input generation](fixtures.py)

The verifier checks both extrema against 1,259,712 change and offset combinations, tests every witness, checks 300 additional models over six radii and independently evaluates constructions attaining the report bound. A 24-group case checks domains spanning two trillion ticks. Rerun with `--build` only to regenerate the derived CSVs and example from the fixture.

## Repeat local signature verification

Use Python with PyCA cryptography and a Node.js executable on the path. See [tested versions](evidence/versions.json). Use a new output directory each time.

```sh
tmp=$(mktemp -d)
python3 -B lab.py "$tmp/run"
cmp evidence/observations.csv "$tmp/run/observations.csv"
python3 -B verify.py --evidence "$tmp/run"
```

[Python](lab.py) signs the old epoch records and [Node](node.cjs) signs the new epoch records. Both verify all 3,840 Ed25519 signatures, totaling 7,680 calls per campaign. Two fresh-key runs produced identical observation files. Only generated parameters, outcome flags and software versions are saved. Replay of an observation file cannot independently prove a cryptographic operation ran.

This fixture uses local processes and ephemeral test keys. No network, external timestamps, production identity store or deployment data are used. Clock models, window boundaries and timing inputs are deliberately synthetic. The results characterize the exercise. No error prevalence, general library assurance or publication priority is claimed.

Compile the paper with `tectonic main.tex`.
