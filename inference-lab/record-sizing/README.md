# TLS Padding Beyond a Fixed Catalog

Edgar Uribe · Working paper · 23 December 2026 · 13 pages

[Paper](Record-Sizing.pdf) · [LaTeX](paper/main.tex) · [BibTeX](../cite/Record-Sizing.bib) · [RIS](../cite/Record-Sizing.ris) · [Earlier catalog study](../record-order/)

A publisher adds a file to an encrypted collection. Can it still keep its promise about extra bytes, even if the new file has a size it has never seen? We compare three ways of choosing one public write size for the entire connection. In each case, the sender fills the last write of each object and puts its length inside the encrypted stream.

## What the ceiling buys

The proof covers all 15,939 integer frame sizes from 446 through 16,384 bytes. A frame includes a four-byte prefix. Overhead is relative to sending that frame in one record with 22 bytes of TLS overhead. Every unit used by the policy must fit the ceiling on every frame size. The expectation averages over the choice of unit before taking the worst frame size.

| Policy | Peak expected overhead | Largest realized overhead | Sizes that can exceed 40% |
| --- | ---: | ---: | ---: |
| Earlier policy fitted to 113 certificates | 31.0479% | 45.5319% | 52 |
| Optimal policy over the interval | 31.0502% | 39.9632% | 0 |
| Best single unit, 107 bytes | 38.7097% | 38.7097% | 0 |

The 52 sizes come from an arithmetic sweep. Neither measured collection contained a violation. Compared with the earlier policy, the interval guarantee costs about 29 extra bytes per certificate and 52 per signed commit payload on the two collections, giving each object equal weight. The earlier policy remains useful if admission is restricted to known sizes.

## What went through TLS

We replayed 113 public Certifi certificates and 100 public signed commit payloads from sigstore-python over local TLS 1.3. GitHub reported the signatures as valid when collected. We checked payload digests for reproducibility. This experiment does not independently validate the signing identities.

OpenSSL and two Go versions together used 2,220 connections and 2,689,239 application records on one machine. All 1,480 order comparisons matched. At larger write sizes Go's initial splitting of writes added up to nine records per stream. The ten sizes in the optimal policy are below this splitting threshold. The comparison covers record lengths for the same collection without visible object boundaries. Timing, packetization, changing the collection and production throughput are outside the guarantee.

## Reproduce the results

Check out the full repository. Run the following commands from this directory using Python 3.12. The first two checks use the archived reports and sibling project files. They work offline without third-party packages.

```sh
python3 -B interval.py | cmp - interval-results.json
python3 -B compare_policies.py | cmp - comparison.json
```

[Exact certificate](interval-results.json) · [Policy comparison](comparison.json) · [OpenSSL traces](openssl.json) · [Go traces and tests](go/README.md) · [Input digests](commits.json)

For a fresh run, use the [parent environment](../requirements.txt). The first command fetches the pinned public objects. The second opens only local TLS connections. Follow the [Go instructions](go/README.md) for both Go versions. An alternate library version or negotiated cipher can change the report.

```sh
python3 -B objects.py --download
python3 -B openssl_replay.py > local.json
cmp local.json openssl.json
```

The original code is [MIT licensed](LICENSE). The manuscript is a separate work by Edgar Uribe. Credit the paper and the original sources when using the results.
