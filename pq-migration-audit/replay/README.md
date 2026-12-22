# Checking the joins behind a TLS rollout decision

Edgar Uribe · 22 December 2026

**Reordering one report can reverse the decision if rows are matched by position.** In a controlled check, moving the first 50 back-hop events to the end changed two position-based decisions in opposite directions. Every event, identifier and per-hop total was preserved. Matching on the schedule and request identifier kept both decisions stable.

## Reproduction

A same-host rerun used the original loopback [pooled HTTPS](https://github.com/edgaruribe369/ntt-conformance-results/tree/b36f9fadeaf58e2c9b211a285d7696a81c856b5e/studies/2026-12-22/pool-study) and [HTTP/2](https://github.com/edgaruribe369/ntt-conformance-results/tree/b36f9fadeaf58e2c9b211a285d7696a81c856b5e/studies/2026-12-22/h2-study) scripts. The two normalized outputs matched the saved files byte for byte. [recount.py](recount.py) uses standard Python and in-memory SQLite. It does not import either original audit. [result.json](result.json) contains the independent calculations and hashes.

| Schedule | Hybrid sockets on each hop | Hybrid requests on each hop | Both hops hybrid | Meet 930 of 1,000? |
| --- | ---: | ---: | ---: | --- |
| Light | 99 / 100 | 999 | 999 | Yes |
| Aligned | 99 / 100 | 950 | 950 | Yes |
| Separated | 99 / 100 | 950 | 900 | No |
| Split | 99 / 100 | 500 | 0 | No |

These are cumulative distinct sockets on each hop over a schedule. The lab uses one contiguous socket allocation at a time per hop. A 99% figure does not describe concurrent sessions or the time during which a policy was active. A classical exchange still uses encryption.

The HTTP/2 trials together counted 600 measured requests. In each cutover window one new handshake out of one was hybrid and one active connection out of two was hybrid. The hybrid session served 10 or 90 of 100 requests. Subsequent reuse and drained windows had zero new handshakes. Their new-handshake fractions are undefined. Two pre-cutoff warmup requests were excluded.

## Controlled challenge to the joining assumption

Split each proxy schedule into two hop reports. For both the aligned and separated workloads, test every cyclic shift of the 1,000 back-hop records. Compare matching by position with matching by request ID inside each schedule. A positional match ignores identifiers and is intentionally used as a negative control.

| Workload | Keyed count at all shifts | Position count at shift 50 | Shifts where positional count meets 930 |
| --- | ---: | ---: | ---: |
| Aligned | 950 | 900 | 41 / 1,000 |
| Separated | 900 | 950 | 41 / 1,000 |

The positional count ranged from 900 to 950. These are all cyclic shifts of a particular layout, not sampled delivery patterns. Their frequencies have no production interpretation. The result assumes reliable identifiers, one observation per hop per request and complete membership. Duplicates, retries, fan-out and cache hits require a different reconciliation contract.

## Run it

Use the original study folder from the links above. Set LAB to its local path ending in studies/2026-12-22, then run the following commands from this directory. The first command works offline using saved data. The other commands open only loopback sockets and require Node.js and the OpenSSL command. Use an empty temporary output directory.

~~~sh
python3 -B recount.py "$LAB/pool-study/observed.csv" "$LAB/h2-study/observed.json" > replay.json
cmp result.json replay.json
mkdir trial
node "$LAB/pool-study/pool.js" > trial/pool.csv
node "$LAB/h2-study/pool.js" > trial/h2.json
python3 -B recount.py trial/pool.csv trial/h2.json > trial/result.json
cmp result.json trial/result.json
~~~

Tested on Linux x86-64 with Node.js 24.24.0, OpenSSL 3.5.10, Python 3.12.16 and SQLite 3.55.0. A different runtime can change the file hashes. This is a separate implementation of the analysis and a repeat of the original traffic generator. It provides no independent hardware replication or independent human review. Neither trial measures a production deployment or demonstrates a TLS fault.
