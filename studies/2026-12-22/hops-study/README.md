# Can the public HTTPS connection describe the connection behind a proxy?

Edgar Uribe · Functional study · 22 December 2026

A browser can report a hybrid key exchange to a reverse proxy while the proxy opens a conventional connection to the origin. In this local experiment, requests 3 and 4 both used X25519MLKEM768 on the front connection and reported the same cipher suite. Request 3 used X25519 on the back connection. Request 4 used X25519MLKEM768.

## Observations per run

| Client to proxy | Proxy to origin | Requests |
| --- | --- | ---: |
| X25519 | X25519 | 8 |
| X25519 | X25519MLKEM768 | 8 |
| X25519MLKEM768 | X25519 | 8 |
| X25519MLKEM768 | X25519MLKEM768 | 8 |

Every request returned the expected origin receipt. All 64 TLS 1.3 connections reported TLS_AES_256_GCM_SHA384. The groups differed on 16 requests. A release rule requiring both hops to use the hybrid group would approve eight requests. Checking only the first hop would approve 16, including eight that miss that requirement. The design deliberately balances all four combinations. These counts do not estimate deployment frequencies.

## Reproduce

The saved run used Node.js v24.24.0 with OpenSSL 3.5.10, the OpenSSL 3.5.10 command and Python 3.12.16. No packages or external connections are required. Run these commands here without diagnostic or key logging settings.

~~~sh
python3 -B audit.py
node proxy.js > fresh.json
python3 -B audit.py fresh.json
~~~

The first command checks [observed.json](observed.json) and should print [results.json](results.json). The second starts the HTTPS servers on ephemeral IPv4 loopback ports. The third checks that run. The offline audit also rejects five altered copies covering missing or repeated rows, a substituted or missing group and an incorrect connection count. A second local execution produced byte-identical observations and a third produced the same aggregate.

## Method and limits

[proxy.js](proxy.js) uses one Node process with two HTTPS servers. Each server has a fresh, separately trusted localhost certificate generated in memory. Both servers allow both groups. The client and proxy each request a single group on their outbound connection. Each connection checks the hostname, certificate, protocol and absence of resumption. The logged names come from the requesting sockets' getEphemeralKeyInfo calls. A missing or unexpected name stops the experiment. The script checks the response body against a unique request path and counts each server's successful handshakes.

For a two-hop requirement, record the observed group at each termination point and associate the observations with the same request. Missing evidence leaves that requirement unresolved. This run uses sequential requests, fresh connections, a trusted proxy and one runtime on one host. It does not cover pooled connections, independent packet capture, production policy or certificate authentication using post-quantum signatures. The exercise demonstrates a reporting limitation, without claiming a vulnerability.

The parent project's MIT grant covers the original test code only.
