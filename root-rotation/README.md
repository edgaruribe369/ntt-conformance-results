# The Byte Cost of Rotating TUF Roots to ML-DSA

**Edgar Uribe** · Working paper · 23 December 2026

[Paper](Root-Rotation.pdf) · [Source, proofs and references](paper/main.tex) · [BibTeX](../papers/cite/Root-Rotation.bib) · [RIS](../papers/cite/Root-Rotation.ris)

The Update Framework (TUF) requires a client to follow consecutive root versions. Splitting an update can lower the largest file while increasing the total download. This study computes the least costly chain under a per-file limit and shows exactly where a change in that limit forces another batch of signatures.

**Practical example.** For the signed 3-of-5 Ed25519 to ML-DSA-65 fixture, a direct update took 36,702 bytes. Minimizing peak size under the ordinary thresholds reduced the largest file by 642 bytes while adding 17,234 bytes to the complete chain. For a deliberately selected 46-of-68 stress case, a one-byte tightening changed the optimum total by 156,687 bytes under a policy requiring an ML-DSA quorum as soon as one became available. See sections 8–11 for the proof, the control policies and the precise limits.

These are serialized metadata sizes. There are no production traffic or timing claims. An algorithm-specific signature floor is a separate publisher rule. Clients must already support the new scheme. The planner never modifies a repository or chooses which authorization policy to enforce.

## Try the planner

Run from this directory with Python 3.12. The optimizer uses the standard library. These prices include the signature entry text and the serialized public keys.

```python
from plan import Model

m = Model(n=5, t=3, a=2403, A=2709, c=214, p=6704)
path = m.greedy(limit=36060)
assert path == (0, 3, 5)
assert m.report(path)["total"] == 53936
assert m.optimum(36060)[0] == 53936
```

State j means j keys have transitioned. File versions still increase by one. The parameters a and A are the fixed cost and per-replacement growth. c and p are the classical and PQ entry costs. The optional floor tuple has one entry per state including zero. It must be nondecreasing and feasible. Both algorithms return None on infeasibility. The optional h limits the number of changes per update. With equal weights, use the greedy total only when A ≥ c. Otherwise use the exact dynamic program. Weights in the dynamic program start at the final file and run backward.

## Reproduce offline

The signed experiment used Debian 13, Python 3.12, cryptography 50.0.0 with OpenSSL 4.0.1 and the OpenSSL 3.5.10 CLI. Use a clean local directory with these dependencies available and Python assertions enabled.

```bash
set -euo pipefail
python3 -B weighted.py
python3 -B floors.py
python3 -B check.py
python3 -B fixture.py | cmp - measurements.json
```

* [weighted.py](weighted.py) enumerates signer sets and chains for ordinary thresholds through eight keys. [floors.py](floors.py) covers all monotone participation profiles through five keys. Their reference prices come from explicit membership counts.
* [check.py](check.py) compares the planner with dynamic programming, checks the results table and verifies the one-byte formula on 2,325 changes.
* [fixture.py](fixture.py) generates fresh in-memory keys. It signs, serializes, reparses and checks local root metadata. Small cases use a separate OpenSSL CLI check on public inputs. The fixture implements the relevant signature and role checks, not a complete updater. The two builds of OpenSSL share implementation lineage.
* [measurements.json](measurements.json) records sizes and counts only. Rows give initial state, final state, encoded bytes and signature count. False denotes basic participation, True denotes early participation and threshold denotes the threshold switch. The large role sizes and test caps were selected to exercise transitions. Each run uses new keys and compares deterministic sizes.

## Public archive check

Obtain the 16 numbered files from [Sigstore root-signing at 188cafab](https://github.com/sigstore/root-signing/tree/188cafab2cae44fa488fe016155a040cf5132344/metadata/root_history). Point the command at that folder. No signing secrets or live connections are used.

```bash
set -euo pipefail
python3 -B history.py /path/to/metadata/root_history | cmp - history.txt
```

[history.py](history.py) verifies [file hashes](registry.sha256), canonical root key IDs, signatures and overlaps. [history.txt](history.txt) reports version, bytes, shared IDs, shared public points, then two tuples for the observed signatures and separate minima. The tuple fields are row count, distinct point/signature pairs within that version, distinct points, total DER bytes and bytes for distinct pairs. Component minima need not be simultaneous. Version 1 provides the starting record. This is a retrospective accounting check, with no freshness or independent trust-bootstrap claim. Sigstore has described [separate post-quantum infrastructure](https://blog.sigstore.dev/pqc-sigstore/). The in-place migration scenarios here are laboratory experiments.

## Terms

[MIT](LICENSE) applies only to the original Python code. The manuscript, its source and results are separate. Upstream Sigstore files are not redistributed. They remain under the [upstream license](https://github.com/sigstore/root-signing/blob/188cafab2cae44fa488fe016155a040cf5132344/LICENSE). References to TUF, TAP 21, FIPS 204, RFC 9881 and software versions appear in the paper.
