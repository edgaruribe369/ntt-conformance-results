# Ready Between Releases

**Edgar Uribe · December 24, 2026 · Research preprint**

[Paper (PDF)](paper/Ready-Between-Releases.pdf) · [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [Citation](CITATION.cff)

Exact offline defensive migration certificates. Local configuration tuples are reachable iff their entry-event ideal excludes their exit events. The paper develops exact exclusion-order synthesis, model critical-path optimization, permanent gate prerequisites and remaining test obligations. Unknown results are holds, not passes.

* **Measured:** OpenSSL 3.5.10 TLS 1.3 over paired memory BIOs with synthetic credentials. 405 observations across 81 baseline configurations; 1,280 across 256 extended configurations (including repeated baseline profiles). Different configured preferences yield different observed negotiations despite equal capability sets. No networking or external targets.
* **Public structural input:** 14 selected RPC dependency addresses from a pinned Online Boutique manifest; see data/online-boutique.json. Not actual cryptographic configurations, traffic or timings.
* **Modeled:** 42 events; scoped order 107 strict precedence relations vs global wave 441. All reachable obligations pass under the fixture assignment. Across 62 deliberately skewed profiles, completion 52 vs 100 abstract units, no typical median gain or stress gate-time gain. Scoped requires more availability cells than global wave (686 vs 434).
* **Mathematical validation:** separate direct enumeration oracles for stage-pair/workflow reachability, minimum critical path, pending tests and gate prerequisites.

Proofs depend on finite atomic monotone stages, explicitly complete inventory and stable scoped policy evidence. Live-system security is not proven; rollback, session state, trust lifecycle, incomplete inventory and changed identities need separate validation.

## Reproduce

Python 3.10+ standard library; fixture additionally requires OpenSSL 3.5.10 dev headers/runtime, C compiler, pkg-config. No network or external compute.

```sh
sh test.sh
(cd fixture && sh reproduce.sh)
(cd paper && sh build.sh)
```

- readiness.py: general scoped reachability audit and counterexample prefixes.
- replay.py / replay.json / replay.log: topology and modeled durations.
- independent/: order, hypercell, pending optimizers and independent oracles.
- gate/: exact monotone gate and minimum-cost prerequisite oracle.
- fixture/: C fixture, raw CSV, matrices, verifier and logs.
- paper/: proofs, methods, references.
- SHA256SUMS: project artifact hashes excluding itself.

MIT applies only to original code. Research text is not covered by that license. Factual upstream metadata is attributed to GoogleCloudPlatform/microservices-demo (Apache-2.0 upstream); no upstream source YAML redistributed. Public research preprint, not peer-reviewed publication or FIPS validation.
