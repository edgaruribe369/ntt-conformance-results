# What Trust Store Snapshots Miss

Edgar Uribe · Working paper · 23 December 2026 · 14 pages

[Read the paper](Trust-History.pdf) · [Mathematical proofs](paper/main.tex) · [Results](results.json) · [BibTeX](../papers/cite/Trust-History.bib) · [RIS](../papers/cite/Trust-History.ris)

**Two software projects can both remove a certificate, weeks apart.** At the next review both show it absent. A reviewer can see both removals and still miss the weeks when the projects disagreed.

In October 2026 Certifi removed four roots and subsequently restored three following the [emSign advisory](https://github.com/advisories/GHSA-6q48-6c7w-9gw2). [Mozilla described](https://blog.mozilla.org/security/2026/10/20/protecting-firefox-users-following-the-compromise-of-emudhra-intermediate-certificates/) separate changes to the revocation list and the NSS root store. We measured membership changes in public source files. The files alone cannot establish the effective trust settings of a browser, an installed application or a server.

## Results in the historical replay

We reconstructed 103 files from Certifi, the Node.js bundled CA header and pip's vendored Certifi file. Three initial files and 100 subsequent revisions give 101 joint states. The study runs from January 1, 2019 to December 22, 2026 at 00:00 UTC. Each pair transition is one certificate switching between agreement and disagreement for two sources.

| Retention rule | Snapshots | Individual transitions | Pair transitions |
| --- | ---: | ---: | ---: |
| All revisions | 101 | 561 | 1,122 |
| Monthly observations | 97 | 549 | 948 |
| Quarterly observations | 33 | 549 | 684 |
| Minimum for all joint histories | 59 | 561 | 1,122 |

**A smaller archive answers a narrower question.** There were 403 completed disagreements lasting at least 30 days by commit timestamps. The quarterly observations missed 84 completely. The duration selector kept a witness inside all 403 with 30 interior states plus the two endpoints. No smaller collection can meet this objective on this trace. The replay includes the 30 disjoint intervals proving the lower bound.

The selector receives every event in order and can retain the previous state. It cannot recover changes that no collector recorded. A witness shows a difference existed. Its timestamp alone cannot measure the duration. This is an archive selection tool. It issues no alerts, makes no TLS connections and changes no trust settings.

## Try the offline selector

From this folder, use Python 3.12. For a completed episode lasting at least 30 days, the short [example](example.jsonl) retains indices 0, 2 and 4. The example is illustrative. The reported measurements use the historical data below.

```sh
python3 -B retain.py --days 30 example.jsonl
```

Each JSON line supplies `at` in UTC and `stores`, a map from a stable source name to the full list of identities present at that instant. Use unique identifiers, such as SHA-256 hashes of complete DER certificates. Supply every source in every observation and use strictly increasing timestamps. The timed mode covers only episodes with an observed start and end. An episode already active at the beginning or still active at the end is excluded.

For the full per-certificate sequence, supply just the source maps, one per line. The selector keeps each identity's distinct consecutive states in order. This mode can combine changes to unrelated identities and omits exact timestamps.

```sh
python3 -c 'import json,sys; [print(json.dumps(json.loads(s)["stores"])) for s in sys.stdin]' < example.jsonl > local-stores.jsonl
python3 -B retain.py local-stores.jsonl
```

Use a separate protected archive for original events, signatures, dates and provenance. The output contains the supplied identifiers. Keep internal inventories local. Collect output only after a successful process exit.

## Reproduce and inspect

The [manifest](manifest.json) pins each public input. We used GitHub's path-filtered commit history for each default branch, taking the latest baseline before the start and changes within the window, ordered by committer time. Times can differ from release, publication or adoption. pip and Certifi are related series. The [results](results.json) include a two-source check without pip, public-key grouping, calendar offsets and coarser time resolution.

The [compact history](history.json) has one identity namespace for certificate DER and another for SPKI. We assign integer IDs in digest order. Each event lists time, source, additions and removals. The replay works offline with the standard library.

```sh
python3 -B replay.py | cmp - results.json
python3 -B plot.py | cmp - paper/frontier.tex
python3 -B -m unittest -v
sha256sum -c SHA256SUMS
```

For `full` the three entries are individual, vector and pair counts. Calendar rows prefix the number of observations and distinct event positions. The two greedy rows prefix the number of retained snapshots. The frontier and witness arrays use zero-based indices. Episode durations are seconds summed across certificate and source-pair combinations, including overlapping periods.

To repeat extraction from the original public files, use a clean environment with `cryptography==50.0.0`. The following optional command downloads the pinned files, checks their digests and compares the reconstructed histories with the archive.

```sh
python3 -B extract.py local --download
```

To rebuild the manuscript run `pdflatex main.tex` twice inside `paper/`. Sections 3–5 give the loss identity and sharp two-input test bound. Sections 6–7 give the selection proofs. Sections 8–12 cover measurements and sensitivity. The source history is a convenience sample. No defect in a cryptographic primitive, client exposure or product vulnerability is claimed.

The [MIT license](LICENSE) applies to the original code. The paper is a separate work by Edgar Uribe. Upstream materials retain their own terms.
