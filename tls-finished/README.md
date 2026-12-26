# The Last Uplink Flight in Post-Quantum TLS

**Edgar Uribe** · Research preprint · Version 1.0 · 25 December 2026

- [Manuscript](paper/TLS-Finished.pdf)
- [LaTeX source and proofs](paper/main.tex)
- [References](paper/references.bib)
- [Public input provenance](PROVENANCE.md)
- [Exact traces and prior art for the shared-uplink example](validation/FINDINGS.md)

This work sizes TLS service through server receipt of the client Finished flight. The shared-uplink simulator serves ready Finished flights first and transmits whole flights without preemption. It gives two counterexamples using measured flight sizes. An increase in downlink rate can raise the largest delay, and a declined offer can complete sooner than accepting it. The separate-lane model restores monotonicity while keeping the ordinary TLS verification rules.

The recorded TLS sizes come from in-memory OpenSSL 3.5.10 peers. The two Delft laboratory clocks supply measured timestamps. Neither is live TLS traffic. Release assignments, queue policy, capacity, propagation and deadlines are scenarios. Arrival of a TLS flight excludes server verification and application readiness.

## What changes when both directions can be sized?

For the intermediate certificate profile on the sweep clock, a fixed 6,000 kbit/s downlink makes the two-decline offer plan look attractive. Its minimum uplink is 1,992 kbit/s versus 2,355 for full handshakes. If the planner can choose both directions at equal unit cost, the ranking reverses. The minimum total for that offer plan is 7,954 versus 7,722 kbit/s for full handshakes. The model requires a 50 ms deadline under every allowed decline placement. Results depend on the given order, offer schedule and service guarantees.

- [Exact joint allocations](joint.json) give rates in the order first client flight, server flight, last client flight. Path indices start at zero. The `cuts` field records the generated constraints. The `short` field retains only paths needed to exclude the preceding total.
- [Sizing algorithm](joint.py) and [worst-delay calculation](reserved.py) use integer arithmetic.
- [Independent checker](validation/check_joint.py) rebuilds each workload, verifies feasibility by dynamic programming and proves minimality without the optimizer. [Second checker](validation/field_joint.py) uses rectangle exclusion and weighted lower bounds.
- [BibTeX](TLS-Finished.bib) · [Citation metadata](CITATION.cff) · [Checksums](SHA256SUMS)

## Reproduction

Use Python 3.12 or later and assertions enabled.

```sh
sha256sum -c SHA256SUMS
sh test.sh
```

Rerun all archived-input checks with the exact original Delft ZIP. The files and expected digest are described in [PROVENANCE.md](PROVENANCE.md).

```sh
sh test.sh /absolute/path/to/link.zip
python3 -B joint.py /absolute/path/to/link.zip | cmp - joint.json
python3 -B study.py /absolute/path/to/link.zip sweep direct | cmp - sweep-direct.json
```

The two final arguments in the last command select `sweep` or `tomography` and `direct` or `chain`. To rebuild the local TLS fixture, run `REMEASURE=1 sh test.sh` with a C compiler and OpenSSL 3.5.10 development headers and library. Other releases can change record sizes. For all tests together use `REMEASURE=1 sh test.sh /absolute/path/to/link.zip`. It opens no sockets and writes no key material. Run `sh paper/build.sh` with LaTeX and BibTeX to rebuild the paper. The tests verify exact rational time and minimum integer reservations.

[MIT](LICENSE) applies to the original code only. The raw third-party archive is omitted. The paper and data are outside the software license. See [input credits](PROVENANCE.md).
