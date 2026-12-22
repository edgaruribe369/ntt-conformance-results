# When 99% hybrid connections produce different rollout decisions

Edgar Uribe · 22 December 2026

All four local workloads had 99 hybrid TLS connections and one classical TLS connection on **each** side of an HTTPS proxy. The fraction of requests using a hybrid exchange on both hops ranged from 0% to 99.9%. Connection totals alone do not identify the covered requests.

## One decision, two opposite outcomes

Suppose at least 930 out of 1,000 requests must use hybrid exchange on both connections. This is an example threshold. The aligned and separated workloads both sent 950 requests over hybrid sockets on each hop. In one, the same 50 requests used classical sockets on both sides. In the other, 50 different requests did so on each side. The true result was 950 in the first and 900 in the second. The target is met only in the first.

| Controlled workload | Hybrid requests on each hop | Both hops hybrid | Both-hop share |
| --- | ---: | ---: | ---: |
| Light classical traffic | 999 | 999 | 99.9% |
| Aligned | 950 | 950 | 95% |
| Separated | 950 | 900 | 90% |
| Split evenly in opposite order | 500 | 0 | 0% |

The last workload places all first-half requests on the hybrid front sockets and the classical back socket. The second half reverses the roles. Both hops remain encrypted. A classical exchange here means X25519. A hybrid exchange means X25519MLKEM768. These are constructed traffic patterns, not claims about how often this happens.

## Reproduce

Run with Node.js v24.24.0 linked to OpenSSL 3.5.10, the OpenSSL 3.5.10 command and Python 3.12.16. No additional packages are needed. Tests use only localhost and create temporary certificates in memory. The first command validates the recorded observations. The next commands collect and check a new run.

~~~sh
python3 -B audit.py
node pool.js > fresh.csv
python3 -B audit.py fresh.csv
~~~

The original and repeat each checked 4,000 sequential HTTP/1.1 requests and 800 TLS 1.3 connections. Both normalized CSVs were byte-identical. The [request table](observed.csv) contains only local ordinals and group symbols H or X. The [summary](results.csv) includes the bounds when the two request marginals are known but the join is discarded. The offline audit also tries four altered copies.

## Design and limits

Each hop opens a fresh agent for each contiguous socket allocation. Node verifies the localhost certificate for each server. The program checks actual socket identity and reported group for each request and compares an origin receipt with the original request path. The expected negotiation must match the socket observation. The two endpoints count accepted handshakes independently. The proxy, client and origin run in one process on one host. This evaluates a reporting assumption. It supplies no production prevalence, latency estimate, signature assurance or security certification.

Use a single request cohort and count each required hop once. When joins are unavailable, use [the bounds calculator](../bounds-study/) with matched request sets. Every rate should identify its denominator.
