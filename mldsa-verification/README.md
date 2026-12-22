# Scheduling ML-DSA verification with a small public-key cache

[Project index](../) · [Citation](CITATION.cff)

Edgar Uribe · 22 December 2026 · [MIT](LICENSE)

**The planner reduced repeated public-key decoding in two changing workloads. The timing data show no stable wall-clock speedup.** Against an alternating scan, the planner reduced imports from 88 to 84 on one profile and from 88 to 80 on another. It tied the scan on both controls. Every run still verified 192 signatures individually with OpenSSL.

This is an offline scheduling experiment. A candidate application is a release service that already has several independent verification batches queued and receives public keys as standalone DER SubjectPublicKeyInfo (SPKI) records. Reordering work within a batch can help retain a few decoded public keys for the next one. The experiment assumes immutable, already trusted registry entries. It makes no change to ML-DSA, its keys or the verification rule.

## What ran

[bench.c](bench.c) generated ephemeral keys and signatures for ML-DSA-44, ML-DSA-65 and ML-DSA-87. Each algorithm used 72 registry slots. Each profile contained six ordered windows of 32 jobs, each with a distinct 96-byte message. The driver prepared a profile once and reused its signed jobs across methods and repeated blocks. The cache held four decoded keys, started empty on every timed run and used strict least-recently-used (LRU) replacement. Each registry index denoted exactly one public-key generation.

| Method | Work order | Decoded keys available during timing |
| --- | --- | --- |
| `parse` | Original | Decode a fresh SPKI and free it per job |
| `lru` | Original | Four-entry LRU |
| `sorted` | Increasing key ID in each window | Four-entry LRU |
| `snake` | Increasing, then decreasing, alternating by window | Four-entry LRU |
| `plan` | Reserved incoming IDs first, other IDs next, reserved outgoing IDs last | Four-entry LRU |
| `resident` | Original | All 72 public keys decoded before timing |

Each import is a call to `d2i_PUBKEY` during a run. Timed work includes computing the permutation, looking up keys, decoding misses, calling the standard verification API once per job, writing verdicts by original job index and freeing temporary keys. The monotonic timer excludes key generation, serialization, initial registry decoding, signing, control runs and the final verdict checks. The resident case has a larger effective cache and pays setup outside the interval. The driver keeps a full registry for all methods, so process memory does not measure the footprint of an isolated four-entry deployment.

Before timing each algorithm and profile, the driver changes one message and substitutes a different key generation on a second job. Each method must reject those two jobs and accept the other 190 in their original result slots. It restores the inputs and checks all 192 timed verdicts on every run. These are functional controls checked by the C program. The timing CSV contains no per-job verdicts. The benchmark covers neither certificate-chain validation nor a production authorization policy.

## Import counts per 192 jobs

The table holds for all three algorithms and all 18 blocks. Each cell gives one run's import count. Savings use `snake` as the four-entry comparison because reversing successive scans already preserves cache locality.

| Profile | parse | lru | sorted | snake | plan | resident | Imports saved vs snake |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| hot | 192 | 4 | 4 | 4 | 4 | 0 | 0 |
| stripe | 192 | 192 | 96 | 76 | 76 | 0 | 0 |
| seam | 192 | 192 | 96 | 88 | 84 | 0 | 4 of 88 (4.55%) |
| shift | 192 | 192 | 96 | 88 | 80 | 0 | 8 of 88 (9.09%) |

In `hot`, four keys fit in cache. The first four decodes suffice. Each other profile cycles twice through 16 distinct keys per window. Arrival-order LRU misses on all 192 jobs. Grouping jobs for a key creates 96 visits. A visit contains both jobs for that key. For these specific ID layouts, increasing scans restart on keys outside the preceding four most recent entries and save no imports between windows.

- **Stripe** repeats exactly the same 16 keys. Both alternating scans and planning hit four keys across each of five boundaries, saving 20 of 96 imports.
- **Seam** alternates two sets sharing the same four low IDs. An alternating scan starts with those four after two boundaries. The planner keeps all four across three nonconsecutive boundaries, saving 12 of 96 imports. Under the model below, this is optimal.
- **Shift** uses two independent groups of three windows. Their boundary intersection sizes are 8, 4, 0, 8, 4. Within each triple the four keys shared at the second boundary belong to the previous group of eight. Reserving those four first leaves four others for the first boundary. The planner hits 16 times across windows and reaches the capacity bound. Alternating scans hit eight times.

## Why disjoint boundary reservations work

Let each ordered window have a set $S_i$ of distinct objects. All jobs for any object in a window form one contiguous visit. Count a hit only at the start of a visit. The cache starts empty, has capacity $C$ equal-size objects, and applies strict LRU on each access. The set of jobs is known in advance. Visits may be permuted within their window, never across windows. Assume $C$ is a positive integer and every window has at least $2C$ distinct objects.

**Theorem.** The largest attainable number of first-access hits equals

$$
H^*=\max_{B_1,\ldots,B_{W-1}}\sum_{i=1}^{W-1}|B_i|
$$

where $B_i$ is a subset of $S_i \cap S_{i+1}$, $|B_i| \le C$ and $B_i \cap B_{i+1}=\varnothing$. Take the two outside reservations $B_0$ and $B_W$ to be empty. Minimum imports are $\sum_i |S_i|-H^*$.

**Upper bound.** For any schedule, define $B_i$ to be the objects that hit on their first visit in window $i+1$. The preceding window ends with only its last $C$ distinct objects in cache. An incoming object must be among those objects. It must also be one of the first $C$ visits in the new window. Otherwise $C$ distinct other visits would have displaced it. Within one window the first and last $C$ visits are disjoint because its size is at least $2C$. The same object therefore cannot account for hits across consecutive boundaries. The observed sets satisfy every constraint, yielding the upper bound.

**Construction.** For each window, serve $B_{i-1}$ first, then all objects in neither reservation, then $B_i$ last. The two reserved groups are disjoint by assumption, so each object receives exactly one visit. At the end of the window every object in $B_i$ remains in cache. The next window begins exclusively with hits on those objects, so no miss evicts a promised object during that prefix. The schedule realizes at least the total reserved hits. Applying this construction to a maximizing choice and using the upper bound proves equality.

**Fixed intersections.** Suppose the intersection at every boundary is the very same set of $d$ IDs. For $m=W-1$ boundaries,

$$
H^*=\lceil m/2\rceil\min(d,C)+\lfloor m/2\rfloor\min(C,\max(d-C,0)).
$$

Pair adjacent boundaries. Each pair can use at most $\min(d,2C)$ IDs in total, and an unpaired final boundary can use at most $\min(d,C)$. Alternating two disjoint subsets of sizes $\min(d,C)$ and $\min(C,\max(d-C,0))$ attains both bounds. Equal intersection sizes without equal IDs do not imply the formula.

**Where the proof stops.** The C planner walks boundaries backward, greedily taking up to four low IDs outside the next reservation. It achieves the counts above. A greedy choice can lose on other inputs. With capacity one and windows $\{0,2\},\{0,1\},\{0,1\}$, taking 0 at the last boundary blocks the first. Reserving 1 at the last boundary permits two hits. For short windows the incoming and outgoing portions may overlap. With capacity two, visits in orders 2301, 012 and 1203 yield four hits, while imposing disjointness would predict only three. The hot profile falls outside the size condition.

[check_schedule.py](check_schedule.py) compares exhaustive within-window permutations with an independent optimization over allowed reservations. It checks 256 four-window sequences at capacity one and 1,296 at capacity two, plus 24 and 36 fixed-intersection cases respectively. It also checks a forward greedy counterexample, changing IDs at constant intersection size and the short-window example. The exact search is for small instances. The benchmark uses the cheaper backward greedy planner.

## Timing evidence

The raw [timings.csv](timings.csv) contains 1,296 runs covering 248,832 timed individual verifications. Within each algorithm and profile, the driver executes six methods in each of 18 blocks. It rotates a six-method Williams sequence, so each method occupies each position three times. This balances position and immediate within-block predecessor counts. Blocks reuse data on one host and need not be independent.

For each block compare like with like. If $t_b$ is the comparison method's elapsed time and $p_b$ the planner's, the percentage saved is $100(t_b-p_b)/t_b$. Positive values favor the planner. The table reports the median of these **paired** percentages followed by the inclusive first and third sample quartiles. Those quartiles describe dispersion. They are not confidence limits.

| Algorithm | Profile | Median time saved vs snake | Middle 50% of paired differences | Plan faster |
| --- | --- | ---: | ---: | ---: |
| ML-DSA-44 | seam | +0.68% | −7.39% to +3.39% | 10 / 18 |
| ML-DSA-65 | seam | +2.56% | −26.40% to +16.25% | 9 / 18 |
| ML-DSA-87 | seam | −8.34% | −23.21% to +1.30% | 7 / 18 |
| ML-DSA-44 | shift | +11.68% | −6.61% to +18.29% | 12 / 18 |
| ML-DSA-65 | shift | +7.43% | −5.12% to +10.77% | 11 / 18 |
| ML-DSA-87 | shift | +4.00% | −15.30% to +10.59% | 10 / 18 |

All six intervals cross zero. Even on the hot control, where both methods import four keys, ML-DSA-87 shows a +11.74% median difference. On the seam workload the same algorithm loses time despite saving four imports. An import count alone cannot predict elapsed time. The data do not identify causes for run-to-run timing variation. They support **no stable wall-clock speedup claim**.

[summary.csv](summary.csv) includes the two controls and all five comparisons against the planner. The method medians and paired millisecond differences refer to a full 192-job run. The median of paired differences can disagree in sign with the difference of the two marginal medians. The saved-import column subtracts plan imports from comparison imports. A negative entry against the resident method reflects its preloaded keys.

## Reproduction

For offline analysis, use Python 3.10 or later and the standard library. These commands leave the supplied timings untouched.

~~~sh
python3 -B check_schedule.py
python3 -B summary.py timings.csv > summary.recomputed.csv
cmp summary.csv summary.recomputed.csv
~~~

[summary.py](summary.py) checks the header, all algorithm, profile, block and method combinations, method positions, job counts, expected imports and positive integer elapsed times. Duplicate and missing trials stop analysis. It pairs by block identity even if lines move. This verifies the recorded structure and arithmetic. It cannot authenticate the host, check raw verdicts or independently reconstruct elapsed time.

The measured environment was a Linux x86-64 virtual host reporting AMD EPYC 9V74, GCC 14.2.0 and OpenSSL 3.5.10. The original run used the following commands in a fresh directory.

~~~sh
gcc -std=c11 -O3 -Wall -Wextra -Werror bench.c -lcrypto -o bench
taskset -c 2 ./bench > timings.csv
~~~

To obtain a new sample, copy `bench.c` to an empty directory before running those commands. Use an available CPU if logical CPU 2 is outside your affinity mask. Record any changes and use the new timing path as the argument to `summary.py`. Compilation requires OpenSSL development headers and a provider with ML-DSA support. The executable writes its runtime OpenSSL version to standard error. Fresh runs generate new keys and signatures. Only the workload, correctness checks and import counts are deterministic. The supplied raw CSV has SHA-256 `d025db740cb501fa53dee73b77953bccbda41925d9dac421d8e6f91a39a1a851`.

## Applicability and prior work

- [Graefe, *Query Evaluation Techniques for Large Databases* (1993)](https://people.eecs.berkeley.edu/~prabal/teaching/resources/eecs582/graefe93queryeval.pdf) describes changing direction on successive inner scans to reuse retained pages. That motivates the alternating control. [Feder et al., *Combining request scheduling with web caching* (CWI, 2004)](https://ir.cwi.nl/pub/4063) study request reordering subject to bounded delay. The present theorem covers a narrower grouped-visit model with fixed windows and strict LRU. No priority claim is made.
- [Anthropic, *crypto-notes*, note 000003, initial release](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000003-fast-mlkem-mldsa/README.md#L31) discusses precomputing internal key representations. Here the application reuses ordinary OpenSSL public-key objects and controls job order. No internal precomputation layout or result from that note was benchmarked.
- [OpenSSL 3.5 documentation for X509_get_pubkey](https://docs.openssl.org/3.5/man3/X509_get_pubkey/) describes a decoded key cached on a retained certificate or request. Such a caller may already avoid a repeated decode. This benchmark explicitly decodes standalone DER SPKI records with `d2i_PUBKEY`. Measure actual decoding frequency first.

A service with enough memory should include a fully resident comparison. A service that changes key generations, trust policy or revocation state must keep those checks current independently of any decoded-object cache. This prototype has no live key rotation, tenant isolation, queueing deadlines, concurrency or network traffic. Its lookahead requires already known windows. Before deployment, compare against the existing production cache on representative, authorized workloads, including small windows and changes in key popularity. Measure end-to-end latency, memory, queue delay and throughput across independent hosts. A deployment decision requires evidence beyond these import counts.
