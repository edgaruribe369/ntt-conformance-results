# Loading several signed model components in one transaction

Edgar Uribe · Offline experiment · MIT

Across 32 paired measurements on one host, eight 4 MiB components loaded in a median 23.70 ms with the new reader and 48.65 ms with the earlier [one-manifest reader](../session/session.py). A separate strict alternating run also favored the new path in 15 of 16 pairs. Single-component results varied across runs.

## What each reader does

All four readers use the same signed release and the same external policy, public keys and generation floor. Each call verifies both signatures once, checks the complete inventory and quality counts, checks every selected sealed record's length and SHA-256 digest, and authenticates every selected record with AES-256-GCM. The caller receives an ordered plaintext mapping only after the full selection succeeds. No result is reused across calls.

- **Together** runs the previous one-manifest transaction unchanged.
- **Context** serializes and hashes the common authenticated context once per transaction. It still appends each slot's distinct canonical name to the associated data.
- **View** also passes a read-only view of the immutable ciphertext and tag, avoiding a Python slice copy. The underlying library can still allocate memory.
- **Overlap** uses the view path. When at least two selected components each contain at least 1 MiB of plaintext, it also starts up to two local digest workers. Their only argument is immutable sealed bytes. The caller waits for each digest and checks it against the signed entry before opening that record. A later record can be hashed while the caller opens an earlier one. The thread pool is joined on success or failure.

The threshold is an experimental policy. No workers run for a single record or for these 4 KiB cases. The workers share process memory. This is a scheduling choice, with no additional isolation boundary.

## Paired results

Two fresh processes ran four warm-up blocks and 16 measured blocks each. Each block timed all four methods. A balanced four-order rotation placed each method in every position once per cycle, with each ordered adjacent pair appearing once. Times are medians in milliseconds for each complete selection. Ratios are medians of paired times, so they can differ from ratios of the displayed medians.

| Bytes each | Count | Together | Context | View | Overlap | Digest only | Together ÷ overlap | Overlap faster |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 KiB | 1 | 0.529 | 0.524 | 0.542 | 0.586 | 0.004 | 0.97× | 13/32 |
| 4 KiB | 8 | 0.657 | 0.597 | 0.660 | 0.650 | 0.024 | 1.07× | 20/32 |
| 1 MiB | 1 | 1.737 | 1.898 | 1.733 | 1.652 | 0.726 | 1.07× | 21/32 |
| 1 MiB | 8 | 16.231 | 15.409 | 15.190 | 12.574 | 6.836 | 1.39× | 26/32 |
| 4 MiB | 1 | 5.567 | 5.722 | 5.474 | 5.186 | 3.762 | 1.07× | 20/32 |
| 4 MiB | 8 | 48.647 | 46.177 | 39.265 | 23.704 | 24.142 | 2.03× | 30/32 |

With the **view** path as the stronger serial control, the paired ratios for eight 1 MiB and eight 4 MiB components were 1.26× (25/32) and 1.72× (30/32). The serial digest probe covers the same selected sealed bytes after each block. It omits policy, signatures and decryption. It measures a separate task whose time cannot be subtracted from the other timings.

### Confirmation with two methods

A third fresh process measured only together and overlap, alternating which ran first on every pair. This follow-up used two warm-up pairs and 16 measured pairs per case. It is reported separately.

| Bytes each | Count | Together ÷ overlap | Overlap faster |
|---|---:|---:|---:|
| 4 KiB | 1 | 1.11× | 9/16 |
| 4 KiB | 8 | 1.28× | 15/16 |
| 1 MiB | 1 | 0.92× | 5/16 |
| 1 MiB | 8 | 1.43× | 15/16 |
| 4 MiB | 1 | 0.88× | 5/16 |
| 4 MiB | 8 | 1.72× | 15/16 |

## Interpretation

The large multi-component cases support benchmarking overlapped record checks on the target loader. At eight 4 MiB records the paired ratios across the first two processes were 2.21× and 1.75×. Scheduling, memory bandwidth and order can change the result. The follow-up reversed the small apparent gains for individual 1 MiB and 4 MiB records. These measurements do not establish a universal break-even size, throughput under concurrent clients, or savings in total processor time.

Inputs were already in memory on one Linux x86-64 host with Python 3.12.16 and `cryptography==50.0.0`. Each case creates an eight-part synthetic release with fresh ephemeral keys. Wall time includes selection assembly, all authorization and authentication, result construction and any thread creation and shutdown. The benchmark checks plaintext equality and order after every call, outside the timer. It excludes publication, fixture preparation, disk, networking, inference and updates to trusted generation state. No key or payload is written to the timing files.

As in the baseline, unselected records receive descriptor checks only. The signed score attests to an issuer's report. The caller supplies independent, current trust inputs and a stable selection. These tests make no claim about real model accuracy.

## Reproduce

Keep this directory at `release-lab/activation/` alongside [session](../session/) and the [delivery package](../../trained-router/delivery/). Run the following from this directory with the dependencies above.

~~~sh
python3 -B -m unittest -v test_activation
python3 -B summarize.py
python3 -B benchmark.py > local-first.json
python3 -B benchmark.py > local-second.json
python3 -B summarize.py local-first.json local-second.json
python3 -B confirm.py > local-confirmation.json
~~~

[First process](results.json) · [Second process](repeat.json) · [Paired summary](summary.json) · [Alternating confirmation](confirmation.json)

Seven functional tests cover all nonempty subsets of four components, byte order, associated data equivalence, independent fixture serialization, quality acceptance, scope, generation, both trusted keys, complete descriptors, invalid records, late failure and per-call operation counts. The concurrency tests check which threads digest and open records.
