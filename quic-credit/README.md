# Before the First Acknowledgment

**Sparse Minimax Planning for Post-Quantum QUIC**  
Edgar Uribe · Research preprint · December 25, 2026

[Paper and proofs](paper/QUIC-Credit.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [Cite this work](QUIC-Credit.bib) · [Offline calculator](compare.py) · [Tests](test.sh)

A client often sends its first QUIC datagrams before it knows the server's certificate chain. How many bytes should the client send if the goal is to fit the server's first flight before further feedback? Two limits matter. Client bytes increase the server's pre-validation allowance. They cannot expand the server's initial congestion window.

## What changes a decision?

At a 1,263-byte UDP payload cap, five more projected certificate bytes force one more server packet. The server total rises from 11,336 to 11,391 bytes. Three client datagrams can supply enough credit for the first case. The second needs a fourth, pushing the minimum from 3,779 to 4,800 client bytes. Only 8 of 2,680 eligible layout comparisons had a spread above 100 bytes across templates. Even a two-byte header change moves the peak. Check neighboring caps and actual packet layouts before using a threshold.

The paper proves an exact formula for the cost of limiting a randomized policy to a small number of choices and gives a dynamic program for selecting those choices. At the same cap, with all 78 profiles and a 2,400-byte-equivalent penalty per miss, the best fixed choice has worst expected regret of 1,200. Choosing 2,400 or 3,779 bytes with equal probability brings that to 689.5. Unrestricted randomization reaches about 676.224. Regret compares cost with a planner that knows the profile. The profile must be fixed independently of the draw.

**A low expected cost can still permit a miss.** The two-choice policy misses half the time at a threshold of 3,779. If every feasible profile must fit, use the largest reachable threshold and review window-limited cases separately.

## Try the calculation offline

Run from this directory with Python 3.10 or newer. No packets are sent.

```sh
python3 -B compare.py 1263 2400
python3 -B compare.py 1263 2400 --support 2 --server 11336 11391
```

The first command uses the full catalogue. The second replaces it with just two scenarios, so its optimal policy differs. Arguments are the UDP payload cap in bytes (1,200 through 1,472, conditional on path and peer support) and the chosen cost of missing a fit in byte-equivalents. Optional server sizes are complete server UDP payload totals across all datagrams, including QUIC overhead. Do not supply raw certificate or TLS lengths.

The calculator assumes a 1,377-byte ClientHello, a single receive batch, no address token, a server window of ten maximum datagrams and the Initial packet overhead in Section 2. It returns exact fractions and example client datagram lengths. It does not estimate round trips, throughput, loss or security.

## Reproduction

```sh
sha256sum -c SHA256SUMS
bash test.sh
TLS=1 bash test.sh
TLS=1 bash test.sh /path/to/webpki/tests/amazon
sh paper/build.sh
```

- Run the checksum check before rebuilding. The PDF can vary with fonts, build date and TeX installation.
- The default suite needs Bash, cmp and Python's standard library with assertions enabled. It checks all 21,294 modeled paths, 2,680 layout summaries and 3,276 games. Independent checks in [validation](validation) include bitset reachability, packet filling, payoff matrices, support enumeration and small exact vertex problems.
- The TLS option needs a C compiler and OpenSSL development libraries with external QUIC TLS callbacks, X25519MLKEM768 and ML-DSA support. Tested with OpenSSL 3.5.10. It repeats six in-memory TLS exchanges three times and compares lengths with [flights.csv](flights.csv). Other builds may encode messages differently. The fixture in [measure.c](measure.c) adapts Edgar Uribe's MIT-licensed [earlier TLS measurement code](https://github.com/edgaruribe369/ntt-conformance-results/tree/main/tls-finished).
- The optional directory enables checks against 20 distinct archived certificate files using Python cryptography, tested with 50.0.0. See [input provenance and extraction](inputs/PROVENANCE.md) for the pinned rustls webpki revision, Amazon Trust Services fixture credits and limitations. The upstream files are not redistributed.
- Building the paper uses pdfLaTeX and BibTeX with geometry, AMS packages, booktabs, microtype and hyperref.

## What was measured?

[Local TLS lengths](flights.csv) and [historical certificate metadata](inputs/metadata.csv) are measurements. The 72 replacement profiles are length projections. The archived pairs come from one demonstration series. They do not establish deployment frequencies. Every packet layout and planning outcome is modeled.

[paths.py](paths.py) generates [paths.csv](paths.csv). A blank need means the server exceeds the modeled window. [policy.py](policy.py) implements the exact solver. [study.py](study.py) generates [games.csv](games.csv) and [layout.csv](layout.csv). [report.py](report.py) produces [report.txt](report.txt). The tests rebuild derived tables in temporary storage and compare the archived outputs.

The [MIT license](LICENSE) applies to original code only. It excludes the paper and data. Upstream materials retain their own terms.
