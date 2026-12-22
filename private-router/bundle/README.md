# One signed index for a synthetic router release

Edgar Uribe · 22 December 2026

A consumer loading all 16 components can check one ordered index and verify just two signatures, down from 32. **The index saved 50,045 bytes on a full load and cost 550 extra bytes when requesting one component.** Both approaches check Ed25519 and ML-DSA-65. Every requested record still requires its own AES-256-GCM key and authenticated decryption.

The experiment uses equal-size synthetic placeholders for an offline release with one owner, consumer, policy and trust authority. It contains no model weights or live delivery service. It measures packaging and loading already available bytes in memory. It provides no evidence about model quality, network performance or changes to access rights.

## What was counted

| Component count | Full load, separate signatures | Full load, signed index | Full bytes saved | Extra bytes for one cold read |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 29,929 | 29,999 | −70 | 70 |
| 2 | 59,858 | 56,587 | 3,271 | 102 |
| 4 | 119,716 | 109,763 | 9,953 | 166 |
| 8 | 239,432 | 216,115 | 23,317 | 294 |
| 16 | 478,864 | 428,819 | 50,045 | 550 |

The 16-component full load saved 10.45%. For a single requested slot, delivery grew from 29,929 to 30,479 bytes, or 1.84%. Cold here means the caller verifies evidence afresh on every request. Keys and bytes are already in memory. A one-slot read supplies only the final record, its key and either its signature pair or the entire signed index.

- The caller already knows the release context, expected count, slot numbers and public keys. The context is the 32-byte SHA-256 digest of a fixed JSON array identifying the synthetic owner, policy, consumer, release, key generation and algorithm suite. Counts and zero-based slots are two-byte unsigned big-endian integers.
- Each plaintext has a 288-byte header and a 26,240-byte placeholder. The authenticated associated data is `RTE1`, context, count and slot, totaling 40 bytes. The header repeats this binding with zero padding. A fresh, independent AES-256-GCM key seals each record. A 12-byte nonce, 26,528 encrypted bytes and 16-byte tag total 26,556 bytes. Both methods use exactly the same sealed records.
- The separate approach signs `SIG1`, the associated data and the entire sealed record together. The prefixes and binding are reconstructed from the trusted request. The transmitted detached pair contains 64 Ed25519 bytes and 3,309 ML-DSA-65 bytes in that order.
- The index signs `IDX1`, context, count and the ordered SHA-256 digests of sealed records. The slot selects the digest position. The full 38-byte prefix, all 32-byte digests and one 3,373-byte signature pair are charged to every request. The loader verifies both signatures, checks the expected prefix and compares every requested digest before decrypting. All selected headers must match before the function returns.

For $k$ requested components out of $n$, delivery saves $(k-1)\times3373-(38+32n)$ bytes. At $n=16$, two requested records already justify the index on byte count alone. These totals exclude key distribution, certificate chains, transport envelopes and separately provisioned request metadata.

## Secondary timing results

Linux x86-64, Python 3.12.16, `cryptography` 50.0.0. Each comparison used 17 paired trials with alternating order, starting with separate signatures. The table gives marginal median elapsed times and the median paired percentage saved, computed per trial as $100(1-t_{index}/t_{separate})$. The middle 50% uses inclusive quartiles.

| 16-component release | Separate | Index | Median paired saving | Middle 50% | Index faster |
| --- | ---: | ---: | ---: | ---: | ---: |
| Package after sealing | 34.634 ms | 2.033 ms | 94.66% | 89.71% to 96.76% | 17/17 |
| Load all | 9.471 ms | 1.131 ms | 87.53% | 79.24% to 91.60% | 17/17 |
| Load one | 0.410 ms | 0.405 ms | 11.68% | −3.18% to 25.97% | 11/17 |

Packaging times include constructing and signing evidence after a common sealing pass. The producer signs 16 messages with each algorithm separately or one index with each algorithm plus 16 explicit hashes. The full reader checks 16 or one signature per algorithm respectively, opens 16 records either way and computes 16 additional record hashes for the index. Both one-slot readers verify one signature of each type and open once. The index reader also hashes one record. A one-slot time advantage remains uncertain.

This single-host microbenchmark reuses in-memory inputs, with no cached verification verdicts. Key generation, sealing, request selection, network, disk, key retrieval and output comparison are outside the timed regions. Paired differences can vary even for identical work. The 1-component full and one-slot cases are useful repeat controls.

## Conditions for use

An index authorizes a particular ordered release only under the caller's existing trust policy. Independent component owners or distinct signing permissions may require their own signatures. A partial consumer sees index size, order and every digest. These can expose relationships among records. Keep distinct authorization domains separate and preserve all license and access restrictions. Key provisioning must independently enforce which records a consumer can open.

Changing any component requires signing an updated index. Use fresh key material and nonces when resealing and maintain trusted generation and freshness state outside the package. The sample binds the release into every record, so changing that context requires resealing all records. Individually signed records alone do not commit to the exact sibling bytes. Stage a complete verified release before atomic activation. Reading one selected slot checks only that slot's membership, leaving other slots' availability and decryptability untested.

## Reproduce offline

With the specified library already installed, run `python3 -B bundle.py > new-results.json`. [bundle.py](bundle.py) generates temporary keys in memory, checks both signer identities separately, tests wrong release, incorrect record key, repeated slot, swapped slots where applicable and truncated index, and checks every restored plaintext. [results.json](results.json) records the measured counts and paired nanosecond samples. No key material is persisted. Fresh timing values will vary.

## Repeat and related work

A [second run](repeat.json) on the same host reproduced the exact byte counts. All 17 full-load pairs favored the index at 16 components. The median paired saving was 86.35% with the middle half between 83.25% and 87.57%. For a one-slot read the interval again crossed zero. See the [cross-checks](../test_followup.py). Install the [parent requirements](../requirements.txt) in an isolated Python environment before running the experiment.

Signed metadata and model digests are established practice. Compare [The Update Framework](https://theupdateframework.github.io/specification/latest/), [OpenSSF Model Signing v1.0](https://github.com/ossf/model-signing-spec/blob/main/spec/v1.0.md) and [Sentry](https://arxiv.org/abs/2510.00554). This prototype measures two layouts for one authority and a fixed two-signature policy. It does not implement those specifications. A partial read authenticates only the requested resources against a release. It cannot support a claim of complete model verification.

[Return to the project](../) · [Related gate experiment](../quality/)
