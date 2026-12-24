# Choosing Hybrid TLS Key Shares Under QUIC Retry

**Edgar Uribe** · Working paper · 23 December 2026

[Paper](Flight-Audit.pdf) · [Source and bibliography](paper/main.tex) · [BibTeX](../papers/cite/Flight-Audit.bib) · [RIS](../papers/cite/Flight-Audit.ris)

A 4,390-byte ClientHello took four client datagrams before Retry and five after it. Removing one byte restored four on repeat. We observed the transition by changing the length of a local test name and checked packing with sender frame logs. [RFC 9000 §17.2.5.3](https://www.rfc-editor.org/rfc/rfc9000.html#section-17.2.5.3) already anticipates extra Initial packets.

The paper measures seven offers of the [three RFC 10024 hybrid shares](https://www.rfc-editor.org/rfc/rfc10024.html#section-4.1) and asks how much a client can gain by using message size when it cannot predict the one hybrid group a peer accepts. Under the measured cost table, an optimal conditional distribution saves **at most 300 client UDP payload bytes on average** over the best common distribution. A tighter limit on TLS HelloRetryRequest within each size class can reduce that advantage to zero. The bound concerns client traffic through the final ClientHello. No latency or deployment prevalence was measured.

## Reproduce

Run from this folder in a clean checkout with Python 3.11 or newer, Bash, a C compiler, cmp and the OpenSSL CLI, shared libraries and development headers. The recorded setup was Debian 13 amd64, OpenSSL 3.5.10 with QUIC and qlog support. Other versions, providers and system policies may change the table.

```sh
python3 audit.py
python3 verify.py
bash reproduce.sh
```

The first command checks the measured table and solves the weighted examples. The second uses exact rational arithmetic to verify 1,170 optimization problems. The third repeats both and compares fresh measurements byte for byte with the checked-in CSV files. It generates throwaway credentials, uses in-memory datagram BIOs and deletes temporary files on normal exit. Use a local working directory outside any public synchronization service. Only the second driver uses temporary qlog data.

For the paper, run `pdflatex main.tex` twice inside `paper/` with Latin Modern and the packages named in the source. References are embedded in the TeX file.

## Read the evidence

* [measured.csv](measured.csv) has one row per list, SNI length, nonempty offer mask and required group. The lists are `only` (H) and `mixed` (M). M also advertises X25519 and P-256 without their shares. The servers accept hybrid groups only. Group numbers 0, 1 and 2 denote X25519MLKEM768, SecP256r1MLKEM768 and SecP384r1MLKEM1024. Bit j in the mask sends group j's share.
* `ch1` and `ch2` include TLS handshake headers. A zero second length means no HRR. `before`, `after` and `second` count 1,200-byte client datagrams in the original burst, token-bearing repeat and changed ClientHello. Their sum is `total`. `retry` counts server Retry datagrams emitted in this schedule. The client processes one. `hrr` records the separate TLS exchange.
* [Independent frame check](threshold/check.py) matches sender qlog offsets, lengths and padding against header fields from a second driver. Its [126 cases](threshold/reference.csv) include a second boundary at 2,196 bytes. Both drivers use the same QUIC implementation. No real hosts were contacted.
* [lengths.csv](lengths.csv) contains counts of ASCII name lengths from CISA's [current-full.csv at 5317b45](https://github.com/cisagov/dotgov-data/blob/5317b45cf28b4d3727f705910264526316f9cfe4/current-full.csv), [CC0 1.0](https://github.com/cisagov/dotgov-data/blob/5317b45cf28b4d3727f705910264526316f9cfe4/LICENSE). Source SHA-256 is `2c260192caac7bc5f191875d8d225beeb0734d3e70106aafc07a99bb299e605b`. With that CSV available locally, run `python3 registry.py /path/to/current-full.csv | cmp - lengths.csv`. We give every registration equal weight and use local names of matching lengths. There is no inference about traffic or protocol support at those domains.
* [audit.py](audit.py) includes modeled token lengths. The 61 and 73 byte examples use the format from [aioquic 1.7.0](https://github.com/aiortc/aioquic/blob/1.7.0/src/aioquic/quic/retry.py) with two eight-byte identifiers. Only the 60-byte case was run. The 256-byte sensitivity case breaks group symmetry. Recheck the cost table before using the formula.

## Terms

The [MIT license](LICENSE) covers only original C, Python and shell code in this folder. The paper and its source are separate. External specifications, software and datasets retain their own terms. Cite the paper using the versioned record above.
