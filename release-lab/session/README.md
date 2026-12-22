# Verify one signed model inventory per local read

Edgar Uribe · 22 December 2026 · MIT · Offline experiment

A process loading several components from the same signed release can authorize that precise inventory once for the whole request. In two runs on one host, the eight-component path was faster in 32 of 32 pairs at 4 KiB per component and 30 of 32 pairs at 1 MiB. For a single component, neither size showed a consistent benefit.

## What changed

Both paths receive identical bytes from one publisher, an independently supplied trusted policy, a positive generation floor and two trusted public keys. Both return a mapping only after every requested component succeeds.

- **Separate** uses the [original reader](../../trained-router/delivery/delivery.py) once per component. It authenticates the entire signed manifest each time.
- **Together** snapshots one selection and validates the policy, floor, Ed25519 and ML-DSA-65 signatures, signed quality counts and all inventory descriptors once. It still checks the signed size, SHA-256 digest and AES-256-GCM authentication for **every** requested record using its individual key and associated data. The next transaction starts from scratch.

Eight selections reduce the signature verification count from 16 to 2, with eight digest checks and eight authenticated decryptions on both paths. The measured difference includes policy serialization, metadata validation and Python overhead. It cannot be attributed to signatures alone. A loader that already authenticates one index per selection is performing the same basic optimization.

## Results

The values below pool two fresh processes with 16 alternating pairs each, giving 32 pairs per row. Timings are medians in milliseconds per complete transaction. The ratio is the median of each pair's separate time divided by its together time. It can differ from the ratio of the two medians.

| Bytes per component | Selected of 8 | Separate ms | Together ms | SHA-256 only ms | Paired ratio | Together faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 KiB | 1 | 0.800 | 0.929 | 0.005 | 0.90× | 12/32 |
| 4 KiB | 8 | 6.974 | 0.688 | 0.025 | 9.22× | 32/32 |
| 1 MiB | 1 | 1.653 | 1.647 | 0.649 | 0.94× | 14/32 |
| 1 MiB | 8 | 23.653 | 15.894 | 7.395 | 1.45× | 30/32 |

**Order matters.** At eight small records, median paired ratios were 7.83× when separate ran first and 9.91× when together ran first. With eight large records the corresponding ratios were 1.43× and 1.45×. The small-record result is sensitive to ordering and system noise. It should not be used as a projected production speedup.

The standalone digest probe hashes the same sealed records after each timed pair, including the 28 bytes of nonce and tag per record. It excludes policy, signatures, authentication and application logic. Its cost grows with payload size. It is a diagnostic, not an equivalent verification path or an additive breakdown.

## Reproduce

Keep this folder at `release-lab/session` beside the project's `trained-router/delivery` package, including its tests. Use Python 3.12 with `cryptography==50.0.0`. From this folder, check the seven tests and summarize the saved raw runs.

~~~sh
python3 -B -m unittest -v test_session
python3 -B summarize.py
~~~

For an independent local repetition, save fresh output files.

~~~sh
python3 -B benchmark.py > local-first.json
python3 -B benchmark.py > local-second.json
python3 -B summarize.py local-first.json local-second.json
~~~

The summary includes paired ratios split by which path ran first. [Run one](results.json) and [run two](repeat.json) include raw nanoseconds, ordering, source digest and runtime versions. Tests cover every nonempty subset of a four-slot fixture, request order, changed trust and policy, generation floors, signed quality thresholds, complete descriptor checks, record isolation and operation counts. An independently serialized fixture exercises the same library backend on the same host.

## Measurement limits

The experiment ran on Linux x86-64, Python 3.12.16 and OpenSSL 4.0.1 as reported by the library. Each case uses a fresh synthetic release with eight equally sized payloads and illustrative quality counts. After two warm-up pairs, the timer starts before assembling the selection and stops when the requested plaintext mapping returns. The code compares exact plaintext bytes and order outside the timer on every trial. The experiment excludes fixture creation, key generation, publication, signing, network, disk, model execution and durable state updates. The inputs stay in memory. Neither reader caches a verdict between calls.

Only selected records are authenticated. Unselected inventory entries receive structural checks. The caller must keep the independent trust policy fixed throughout one transaction and supply current freshness state. No keys or plaintext are stored in the output files. A signed score records what the publisher reported. It provides no independent evidence of model quality. The format is project-specific. [OpenSSF Model Signing §8.4](https://github.com/ossf/model-signing-spec/blob/main/spec/v1.0.md#84-manifest-verification) describes separate requirements for full model verification.
