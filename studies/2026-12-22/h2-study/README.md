# New handshakes can miss most requests

**Edgar Uribe** · 22 December 2026 · Local HTTP/2 study

A rollout can show 100% hybrid key exchange in new handshakes while just 10% of requests use the hybrid session. That figure comes from **one new handshake** and a deliberate workload split. A second trial changes only the allocation of requests. Its new-handshake metric is identical but 90% of requests use the hybrid session.

| Old requests at cutover | Window | Hybrid new handshakes | Hybrid active connections | Requests on hybrid connections |
| ---: | --- | ---: | ---: | ---: |
| 90 | Cutover | 1/1 | 1/2 | 10/100 |
| 90 | Reuse | Undefined | 1/2 | 10/100 |
| 90 | Drained | Undefined | 1/1 | 100/100 |
| 10 | Cutover | 1/1 | 1/2 | 90/100 |
| 10 | Reuse | Undefined | 1/2 | 90/100 |
| 10 | Drained | Undefined | 1/1 | 100/100 |

A window with no new handshakes has no defined new-handshake share. The active denominator counts sessions serving at least one request in the window. Every trial holds two client sessions in an explicit pool during cutover and reuse.

## Reproduce

Use Node.js 24.24.0 with OpenSSL 3.5.10, the OpenSSL command and Python 3.12.16 as in the recorded run. Run plain Node with no diagnostic or key logging options. No external packages, DNS lookups or remote endpoints are needed.

~~~sh
python3 -B audit.py
node pool.js > fresh.json
python3 -B audit.py fresh.json
~~~

Compare the output with [results.csv](results.csv). The offline review checks [observed.json](observed.json) against the trial design and rejects five altered copies covering a spurious handshake, a missing window, an absent group, a wrong request count and a duplicate session. Three local executions produced the same results.

## Design

Each trial uses a fresh local HTTP/2 server on IPv4 loopback with an ephemeral localhost certificate. Each client checks the certificate, hostname, h2 negotiation, TLS 1.3 and absence of resumption. The key exchange comes from the client's actual TLS socket. The server assigns a connection ID, echoes it on every response and counts streams. All responses carry the same 64-byte payload.

1. Open one X25519 connection before the cutoff and verify a warmup request. Exclude that request and its handshake from the three measurement windows.
2. Change the client rule so any new connection uses X25519MLKEM768. Open one such connection. Allocate 100 requests across the old and new sessions according to the chosen mix.
3. Reuse both sessions for 100 more requests with the same mix, then gracefully close the old session. Send the last 100 requests on the remaining session.

The two trials together perform 600 measured requests, two excluded warmups and four full handshakes per run. The server supports both groups throughout. The workload uses sequential streams with a fixed allocation. One Node process hosts both ends on one machine. This demonstrates a denominator effect, with no claim about natural traffic patterns, latency, product faults or deployment prevalence. It covers one hop, without measuring certificate migration or a full service path.

## Application

Report new handshake adoption, active-session adoption and request-weighted adoption separately. Keep a mapping for connections established before the reporting window. Classify a request as unknown if its connection evidence is absent. Audit any connection retirement policy against capacity, application errors and latency before rollout.

[HTTP/2 persistence](https://www.rfc-editor.org/rfc/rfc9113.html#section-9.1) supports reuse across reporting windows. One practical example is AWS Application Load Balancer. The [connection log](https://docs.aws.amazon.com/elasticloadbalancing/latest/application/load-balancer-connection-logs.html) fields `conn_trace_id` and `tls_keyexchange` let operators associate a negotiated group with corresponding [access log](https://docs.aws.amazon.com/elasticloadbalancing/latest/application/load-balancer-access-logs.html) entries. Those logs are best effort. The resulting share would describe recorded front-hop requests. No cloud service was used in this trial.

The parent project's MIT license applies to the original test code.
