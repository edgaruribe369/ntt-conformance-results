# Backup Issuer Readiness When Renewal Deadlines Cross

**Edgar Uribe** · Working paper · 25 December 2026

[Paper](paper/Renewal-Exceptions.pdf) · [Proofs and source](paper/main.tex) · [Bibliography](paper/references.bib) · [Date provenance](PROVENANCE.md) · [Citation](CITATION.cff)

An operator can choose one set of TLS jobs to prepare with a backup issuer before learning which outage occurs. The software checks whether each scenario can then finish all affected installations by its deadlines. It allows different release and deadline orders, limited residual capacity and arbitrary affected sets. Each job consumes one interchangeable unit. Budget and dispatch assumptions are in the paper.

## Results

The 26 archived server certificate date pairs give 54 strict order reversals among 325 pairs under a hypothetical two-thirds renewal rule. A separate exercise uses 22 certificates expiring on the same UTC day. The 1,200 settings combine 50 modeled timing draws with 24 stress parameters each. Only the validity dates come from the archive.

- In 772 settings, even full advance preparation misses a capacity constraint.
- In 428 feasible settings, the initial plan and lower bound coincide 383 times. Giving every exceptional job free credit certifies 156 of the same plans.
- The direct assignment model confirms 417 initial optima. Exact completion improves 11 plans by one job each. The largest number of exceptional jobs in the exercise is seven. General exact search can grow exponentially.

## Reproduction

Run this in a copy of the project with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The data extractor alone uses cryptography 50.0.0. All calculations are offline. Keep Python assertions enabled.

    sh test.sh

The script verifies the distributed files, regenerates results.json, checks its expected digest, tests the mathematical examples and compares every calendar with an independently formulated assignment program. The first two solved records appear in [examples.json](examples.json). Each path edge gives a source prefix, destination prefix and weight. Plans use zero-based job indices after sorting by release then deadline. Records with overload contain scenario index, time interval start and exclusive end, confined count and capacity.

To use the core solver alone, supply the prepared releases, exclusive deadlines and scenarios. This example gives the triangle in the paper.

    from reserve import Incident, project, certificate
    from proof import pack, verify, finish

    cases = [Incident((0, 1), 1, (1, 1, 0)), Incident((1, 2), 1, (1, 1, 0)),
             Incident((0, 1, 2), 1, (1, 1, 1))]
    rows = project([0, 0, 0], [2, 3, 2], cases)
    report = certificate(rows, range(3))
    proof = pack(rows, range(3), report)
    verify(rows, range(3), report, proof)
    best, visits = finish(rows, range(3), report)
    assert len(best) == 2

Build the manuscript with a standard TeX Live installation using the command below. It creates paper/main.pdf.

    sh paper/build.sh

[MIT](LICENSE) covers the original code. The paper and results are separate works. Source terms for the certificate dates appear in the provenance note.
