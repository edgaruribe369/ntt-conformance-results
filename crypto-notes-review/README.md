# Seven working papers on cryptography and discrete mathematics

Edgar Uribe · 23 December 2026 · [Review index for all 222 entries](note-index.csv) · [Test record](lab/evidence/run.json) · [PDF checksums](SHA256SUMS)

Start with [Where to Restrict Edge Weights on a Cycle](07-cycle-lists/main.pdf) for the mathematical proposal. On a labelled cycle with 13 edges, constraining four positions leaves between 682 and 2,294 valid assignments. The paper proves the extremal placements, counts ties and explains why changing the overlap between two lists can reverse the answer. Section 7 proposes a follow-up for multiple marks of two types. The general case remains open in this study.

## Papers and source

| Working paper | Main result or scope | Source |
|---|---|---|
| [Where to Restrict Edge Weights on a Cycle](07-cycle-lists/main.pdf) | Exact gap formulas characterize maximum and minimum counts and all ties. For two different restricted lists, their overlap can reverse the optimal placement. | [LaTeX](07-cycle-lists/main.tex) |
| [What Finite Checks Establish in a Collection of 222 Research Notes](06-evidence/main.pdf) | Two list rules admit solutions on the same 959 five-vertex graphs but yield different witness counts. The ordering reverses on graphs with two edges. | [LaTeX](06-evidence/main.tex) |
| [Payment rights and shared proof costs in ledger migration studies](05-ledgers/main.pdf) | An exact permission and deadline test accepts 36 of 512 synthetic route menus. A separate model prices the part of a proof each payment shares. | [LaTeX](05-ledgers/main.tex) |
| [When Does a Larger Public Key Save Bandwidth? Download Frequency in Verifiable and Private Services](04-private-services/main.pdf) | At the nominal sizes a larger key first saves traffic after 126 proofs. With a fresh download every 126 uses, the saving persists from proof 21,422. | [LaTeX](04-private-services/main.tex) |
| [One-use reservations in shared signing and recovery services](03-coordination/main.pdf) | A local allocation rule permits one committed owner. Across 100 synthetic contention trials, 675 initial requests produced 100 matching grants and no later reuse. | [LaTeX](03-coordination/main.tex) |
| [From Verified Instructions to Signed Manifests: What a Signature Field Can Actually Carry](02-assurance/main.pdf) | An exact Base64 capacity bound explains how a 3,309-byte signature can exceed a 4,096-byte field. The study separates binary evidence from delivery checks. | [LaTeX](02-assurance/main.tex) |
| [Accounting for the First Two TLS 1.3 Messages with Hybrid Key Agreement](01-transport/main.pdf) | Standardized shares explain 2,272 of the 2,322 extra bytes in a local TLS comparison. The remaining 50 bytes are on the client side. | [LaTeX](01-transport/main.tex) |

These are independent, AI-assisted working drafts awaiting author review. Each PDF was compiled from its self-contained LaTeX source. The collection makes no claim to an arXiv posting, peer review, security certification or priority. No unpublished third-party artifacts are included.

## Review scope

The original review used the [December 22 snapshot of Anthropic’s crypto-notes](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9). Its introduction is numbered zero. The inventory covers the 222 positive entries and records a review level for each. We examined longer README excerpts for 17 entries, sampled the opening of 154 and classified 51 by heading only. The earlier subject index assigns Note 214 to paper 06. Paper 07 develops a separate counting question from it. The articles distinguish reported results from our own experiments, models and proofs. The original notes and their formal proofs have not been independently validated here.

## Replication

Use Python 3.11 or newer. The mathematics checks require only the standard library. Run the following commands from this directory.

```sh
python3 -B 07-cycle-lists/cycles.py --check
python3 -B 07-cycle-lists/palettes.py
python3 -B 06-evidence/finite.py --check
python3 -B verify_supplements.py
```

The [cycle enumeration](07-cycle-lists/enumeration.json) checks the gap formula, both extrema and their multiplicities. The [four- and five-vertex counts](06-evidence/finite.json) use an absence marker distinct from zero weight. The final command checks the additional reservation, caching and route experiments in papers 03–05, including 100 temporary SQLite trials. All use local fixtures.

To repeat the original 52 tests, use Python with SQLite and TLS 1.3, OpenSSL CLI 3.5 or newer with post-quantum algorithms, and Node.js 22 or newer. The TLS comparison requires a Python build that offers X25519MLKEM768 by default. A different default can produce a visible skip. OPENSSL can point to the command-line executable. It does not select Python’s linked TLS library.

```sh
python3 lab/run.py --json my-run.json
```

Supply a fresh output name. Exit codes are 0 for success, 1 for failures and 2 for incomplete coverage or argument errors. The [reference run](lab/evidence/run.json) has 52 passes, with 23 API or TLS checks and 29 model or example checks. Supplemental enumerations are counted separately.

## Building a paper

Each directory contains a stand-alone article with references in the source. Use an installed Tectonic distribution with its normal TeX packages available. To build a single PDF, run this from the project root.

```sh
tectonic 07-cycle-lists/main.tex
```

Tectonic 0.17.0 with cached dependencies produced this edition. PDF checksums identify these specific distributed files. Rebuilds can change PDF metadata.
