# Which key exchange did the resumed connection use?

Edgar Uribe · Live loopback interoperability pilot · 22 December 2026

The client selected a single group on each connection. The server supported X25519 and X25519MLKEM768. The second connection reused the first connection's TLS 1.3 session ticket. The selected group could stay the same or change. All four combinations were planned in equal numbers.

## Result per measured run

| Initial group | Group on resumption | Pairs | Errors if the first label is reused |
| --- | --- | ---: | ---: |
| X25519 | X25519 | 64 | 0 |
| X25519 | X25519MLKEM768 | 64 | 64 |
| X25519MLKEM768 | X25519 | 64 | 64 |
| X25519MLKEM768 | X25519MLKEM768 | 64 | 0 |

The two final measured runs each contain 256 fresh and 256 resumed connections. All used TLS_AES_128_GCM_SHA256. Client, server and current ServerHello group agreed throughout. Both logs have identical normalized fields. Separate receipts record run IDs, timestamps, source, binary and event hashes. These receipts provide a consistency check only. Preliminary trial runs used to develop the harness are excluded.

The reference is the group number of the current key_share extension on the Go server's outgoing ServerHello, with 29 for X25519 and 4588 for X25519MLKEM768. The server also checked for the selected pre_shared_key extension on resumption. The server's own output is a separate observation path from its ConnectionState. It shares the same implementation. This hook supports only the exact local framing produced here, a complete ServerHello in the first server record. It stops on missing shares or a retry request. It is unsuitable for use as a general traffic parser.

The client uses the public leaf certificate as a temporary trust anchor for localhost. Go creates the ECDSA P-256 private key in memory. On a resumed connection the client can use the earlier authentication context. No fresh certificate or hybrid signature is implied. The application exchanged one ping and pong per connection. The logs exclude tickets, ephemeral share bytes, private keys, application messages and session secrets.

## Reproduce the observations

The public bundle includes the source and [aggregate results](summary.txt). The commands below create fresh local records. The audit is pinned to this matrix and software versions.

Use a trusted local installation of Go 1.26.12, Go 1.27.5 and Node.js 24.24.0 with OpenSSL 3.5.10. Set GO26 and GO27 to the absolute paths of the respective go executables. No third-party modules, external targets or hosted runners are needed. Run on Linux with local loopback enabled. Use an unused output directory.

~~~sh
export GOTOOLCHAIN=local GOPROXY=off GOTELEMETRY=off
"$GO26" build -trimpath -o lab26 lab.go
"$GO27" build -trimpath -o lab27 lab.go
python3 -B replicate.py new-runs ./lab26 ./lab27
cp audit.py test_audit.py test_receipts.py lab.go run.py replicate.py client.js new-runs/
(cd new-runs && python3 -B -m unittest -v && python3 -B audit.py)
~~~

The two server versions each serve their own Go client and the same Node client. Each combination runs all four ordered transitions with 16 pairs per transition. Each pair starts with an empty client cache. The baseline labels are analytical projections applied after measurement. No deployed dashboard was evaluated. All sockets use the host's IPv4 loopback. A local port and a new temporary certificate are allocated for each matrix cell. The output includes only completed experiments. The driver exits on a failed precondition. Use the same platform for strict receipt comparisons, and keep the included sources with their original line endings.

## Interpretation

There are two possible current groups at every fixed combination of version, cipher, runtime pair and initial group. The equal cell sizes make the minimum forced classification error 128 of 256 resumptions on that view. Requiring a decision only when the view determines the answer would defer all 256. Observe the current share or retain an unresolved label. No production prevalence, attack, failure of the TLS implementations, performance advantage, or assurance about all resumption modes follows from this design.

See [RFC 9846](https://www.rfc-editor.org/rfc/rfc9846.html), [RFC 10024](https://www.rfc-editor.org/rfc/rfc10024.html), [Go connection state](https://pkg.go.dev/crypto/tls#ConnectionState), [OpenSSL group semantics](https://docs.openssl.org/3.5/man3/SSL_CTX_set1_curves/) and [Delgado's related study](https://arxiv.org/abs/2605.02978). A PSK-only handshake can have no new asymmetric share. The OpenSSL negotiated-group accessor can reflect the previous connection in that situation. That API caveat is separate from the Node client observation used in this experiment.
