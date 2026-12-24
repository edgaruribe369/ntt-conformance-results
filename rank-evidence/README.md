# Which Tests Still Count?

**Rank Certificates for Post-Quantum Migration Gates**  
Edgar Uribe, December 24, 2026. Research preprint v1.0.

[PDF](paper/Which-Tests-Still-Count.pdf) · [Proof source](paper/main.tex) · [Bibliography](paper/references.bib) · [Citation](CITATION.cff)

Each pending arithmetic obligation contributes a row space. The canonical constant-and-singleton compilation is exact if and only if the original obligation rows pass a finite set of rank checks. Inexact compilation supplies a valid gate and a separating vector. A separate local submodularity criterion accounts for overlap between evidence spaces.

The case study replays a pinned OpenSSL 3.5.10 ML-KEM scalar multiplication extraction. On one machine, three compiler profiles supplied 219 calls and 55,680 checked output coordinates. The modeled cold policy needs four fresh calls with a best union of independent task minima and two with a joint plan. A full prior receipt lets both plans use one call. The restricted catalogs separate required scalar rank from vector calls and show a case where greedy uses three calls and the exact plan uses two. Policies and exit sets are modeled. Measurements concern local compiled source agreement and call counts.

## Reproduce

Run `sh test.sh` from this directory. Python 3.10 or later and a local GCC-compatible compiler with UBSan are required. The test validates the compiler against enumerated kernels, reruns the separate binary-field checker, and builds and replays the pinned C fixture offline. `fixture/README.md` describes the portable and identity-exact replay modes. Build hashes legitimately vary with some toolchains. To rebuild the paper with TeX Live and BibTeX, run `sh paper/build.sh`. `sha256sum -c SHA256SUMS` checks the published package.

The compiler takes a closed prerequisite order, explicit original rows, a proven artifact-specific residual model and a forced ideal if present. A failed compaction retains the original obligations. The fixture models an extraction and canonical source-level features. Other source paths, protocol behavior, deployments and cryptographic security require their own evidence.

Original code is MIT. The OpenSSL excerpt keeps its Apache-2.0 terms, credit and provenance under `fixture/source-fixture/upstream/`. The prose and third-party material are outside the original code license.
