# TLS 1.3 record lengths with Go

Edgar Uribe · 23 December 2026

This local experiment asks two separate questions. Do reordered signed objects produce identical series of record lengths? Does one application write always produce exactly one TLS record? All three tested orders produced the same record lengths for a given condition. With dynamic sizing enabled, some large writes split across multiple records.

## Replay

Use Go 1.26.12 or Go 1.27.5. The program uses the Go standard library only. Complete the parent study's catalog preparation first. Its `data` directory must contain the pinned Certifi bundle in `cacert.pem` and the 100 Sigstore Python objects in `other.txt`, one standard base64 payload per line. In the POSIX shell commands below, set `GO_DIR` to the directory containing this file. The default is the current directory.

```sh
GO_DIR="${GO_DIR:-.}"
(
  set -eu
  cd "$GO_DIR"
  EXTRA='1186,1187,294,174,114,115,122,127,128,133,134,136,137,138,139,140,149,151,153,162,185,198,225,226,227,230,231,232,233,234,235,237,244,245,252,276,277,279,298,299,300,302,304,317,324,432,449,87,100,101,102,103,104,105,106,107,108,109,130,131,132,135,129,141'
  go run main.go -certifi ../data/cacert.pem -other ../data/other.txt -name sigstore-python -extra "$EXTRA" > local.json
  cmp local.json "$(go env GOVERSION).interval.json"
  go test -v main.go main_test.go
)
```

The program also runs on the Certifi catalog alone when both `-other` and `-name` are omitted. Without `-extra` the default grid has ten units. The archived reports use 74 distinct units. Both reports contain the negotiated cipher, so an environment with a different cipher preference may produce a different file.

## What was tested

Each trace uses a fresh authenticated in-memory TLS 1.3 connection over `net.Pipe`. The client verifies the server hostname and a temporary P-256 identity. No catalog item serves as a trust anchor. Session tickets are disabled. Only application records from the server count toward the byte total. The handshake and closing alert are excluded.

Frames carry a four-byte big-endian length and the original payload, followed by zeros until the next multiple of the unit. The sender makes one write per unit. The receiver reads a continuous decrypted byte stream using only the four-byte lengths and the public unit. The harness compares the recovered objects with the expected order after decoding. It parses the sender's ciphertext independently, reading each five-byte outer header and its declared length.

For each catalog the program repeats the full ordered pass enough times to reach 128 KiB before padding. Certifi takes two passes and Sigstore Python one. Three orders are tested on fresh connections. They are original, reverse and a fixed permutation obtained by sorting zero-based indices on SHA-256 of the big-endian 64-bit seed 20261223 followed by a big-endian 32-bit index.

## Reading the results

Each Go release used 888 connections, 144,744 object recoveries and 1,075,716 records. The program compared the complete length vector with the original in all 592 reversal and shuffle comparisons. Each condition stores one of the three identical vectors as pairs of full record length and repetition count. SHA-256 digests cover consecutive big-endian 32-bit record lengths. Each version's aggregate counts all three orders. Both versions produced the same measurements on one host.

| Unit, bytes | Extra records per stream, default sizing | Additional bytes |
| ---: | ---: | ---: |
| 69 tested units through 1,186 | 0 | 0 |
| 1,187 | 1 | 22 |
| 2,048 | 1 | 22 |
| 4,096 | 2 | 44 |
| 8,192 | 4 | 88 |
| 16,384 | 9 | 198 |

In disabled mode one application write always occupied one record here. In default mode the first 1,187-byte write produced two records of 1,208 and 23 bytes. Later 1,187-byte writes produced records of 1,209 bytes. Across all conditions, dynamic sizing accounted for 102 additional records and 2,244 bytes per Go version.

The separate tests in `main_test.go` enumerate the startup model at all 16,384 integer units and compare the full predicted sequences with both archived runs. See `maxPayloadSizeForWrite` in the Go standard library file `crypto/tls/conn.go` for the record-sizing logic. These measurements concern two releases of one stack, repeated writes, one host and a length-only observer. They do not measure network packet timing, customer workloads or throughput.
