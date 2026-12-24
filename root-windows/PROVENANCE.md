# TUF specifications, related work and archive checks

## Published sources

- The Update Framework specification v1.0.34, §§5.1–5.3.10, fixes the update start time, checks consecutive root versions and verifies thresholds from both current and proposed root roles. It persists each accepted root before checking final root expiry. An expired intermediate does not block verification of its successor. Final expiry is strict. See https://theupdateframework.github.io/specification/v1.0.34/#update-root.
- The go-tuf v2.6.0 configuration has a 512,000-byte root file cap and a 256-rotation cap. Its updater verifies and persists each root in the loop. A transfer error other than the absent-file 404 aborts that call. See https://github.com/theupdateframework/go-tuf/blob/v2.6.0/metadata/config/config.go#L89-L91 and https://github.com/theupdateframework/go-tuf/blob/v2.6.0/metadata/updater/updater.go#L622-L659.
- python-tuf v4.0.0 similarly verifies and persists each new root before exiting the loop. It treats 403 and 404 as absent. Its documented caps are 512,000 bytes per root and 32 rotations. See https://github.com/theupdateframework/python-tuf/blob/v4.0.0/tuf/ngclient/updater.py#L307-L332 and https://theupdateframework.readthedocs.io/en/v4.0.0/api/tuf.ngclient.config.html.
- Fredrik Skogman's accepted TAP 21, last modified 2026-09-30, specifies ML-DSA for TUF metadata. See https://github.com/theupdateframework/taps/blob/master/tap21.md. Sigstore's TSC announced a separate ML-DSA-rooted infrastructure on 2026-10-02. See https://blog.sigstore.dev/pqc-sigstore/.
- Brian Romansky, Thomas Mazzuchi, and Shahram Sarkani, *State Machine Model for The Update Framework (TUF)*, 2025-02-25, model the cumulative role-level operations for classical and post-quantum signature choices. See https://arxiv.org/abs/2502.18092.
- Uptane PURE-2 specifies air-gapped update media containing the entire root archive of both roles' repositories. This addresses offline delivery and distribution requirements. See https://uptane.org/enhancements/pures/pure2. FoundriesFactory documents its offline bundle's expiry as a minimum across the included metadata. See https://docs.foundries.io/98/user-guide/offline-update/offline-update.html.
- IETF RFC 9110 (2022-06) §§13.1.5 and 14 specify optional HTTP byte ranges and strong If-Range validators. python-tuf issue 2605 discusses metadata caching and HTTP validation. See https://www.rfc-editor.org/rfc/rfc9110.html#section-13.1.5 and https://github.com/theupdateframework/python-tuf/issues/2605.
- Edgar Uribe, *The Byte Cost of Rotating TUF Roots to ML-DSA* (2026-12-23), measures serialized signed metadata and optimizes rotation for a single per-file cap. Its Sigstore archive analysis accounts for signatures and encoded costs. See https://github.com/edgaruribe369/ntt-conformance-results/tree/main/root-rotation.

## Pinned archives and local checks

| Archive | Revision | Versions | Verification |
|---|---|---|---|
| Sigstore production classical root history | [188cafab](https://github.com/sigstore/root-signing/tree/188cafab2cae44fa488fe016155a040cf5132344/metadata/root_history) | 1–16 | All SHA-256 digests and adjacent thresholds verified by the original Root-Rotation script |
| Sigstore classical staging root history | [92015845](https://github.com/sigstore/root-signing-staging/tree/920158456f6ed02618a53c30ee3a5f54172517fc/metadata/root_history) from 2026-12-24 UTC | 1–16 | Raw Git blob IDs with both thresholds for all 15 adjacent transitions, including P-256 to P-384 |
| Sigstore v2 post-quantum staging root history | [93198a94](https://github.com/sigstore/v2-root-signing-staging/tree/93198a940a439588f4640a3f3d59e7b9845e9bc1/metadata/root_history) from 2026-12-24 UTC | 1 | Raw Git blob ID with bootstrap self-signature verified against the root role's ML-DSA-44 key using TAP 21 scheme version 1 |

The production chain from root 1 contains 85,500 downloaded payload bytes. The classical staging chain from root 1 contains 57,233 payload bytes. The ML-DSA-44 staging bootstrap record is 10,229 bytes, including a 2,420-byte raw signature encoded in hex in its JSON envelope. It supplies no post-quantum transition chain. Both staging repositories are development resources. These offline checks use pinned public material and establish neither a fresh trust bootstrap nor live update behavior.

No upstream archive files need to be redistributed. The repositories license those files under Apache 2.0. Obtain each numbered original file from its commit-pinned archive, place it under the corresponding local directory from the table below, then rerun the checks with Python 3.12 and cryptography 50.0.0. The production script and SHA-256 list are available in the original Root-Rotation project. The independent staging script uses the original script's canonicalization function.

| Archive | Directory |
|---|---|
| Production classical | `roots/` |
| Classical staging | `classic-staging/` |
| PQ staging | `pq-staging/` |

```bash
python3 -B ../root-rotation/history.py roots
PYTHONPATH=../root-rotation python3 -B verify_staging.py | cmp - staging-observed.txt
```

Root versions and expiry are independent state properties. At the 2026-12-24 reference, a clean root-count bound of one step from classical staging version 1 leaves version 2 and its 2028-09-29 expiry. A bound of six steps leaves version 7 and its 2024-06-26 expiry. This is an illustration using the published record times. Any complete application refresh also requires timestamp, snapshot and target metadata checks. A transport interruption can exit before invoking the freshness check, while keeping the verified prefix already committed to storage.
