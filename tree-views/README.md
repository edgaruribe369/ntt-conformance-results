# When Should ML-KEM Recipients Share a Delivery Tree?

Edgar Uribe · Research preprint · 24 December 2026

[Read the paper](Tree-Views.pdf) · [LaTeX, proofs and references](paper/main.tex) · [Citation](CITATION.cff) · [BibTeX](../papers/cite/Tree-Views.bib) · [RIS](../papers/cite/Tree-Views.ris)

A sender can keep key identifiers separate or let a permitted group receive identical encrypted bytes. Under a fixed tree and additive per-recipient costs, testing pairs suffices to tell whether separate delivery is optimal. The paper proves a sharp half-savings guarantee for matching. It also shows how three bytes of DER framing can invalidate a shortcut for excluding groups. The paper gives a more conservative test for that case.

## What the numbers mean

- **Measured locally** — 240 synthetic CMS objects, 1,000 authorized ML-KEM recipient recoveries, 144 native classical control decryptions. [Sizes](sizes.csv) · [Reader output](verification.txt) · [Native controls](control.txt)
- **Modeled** — 12,880 scenarios on nine historical Internet Topology Zoo graphs. With a 4,096-byte payload the median aggregate byte-hop saving for optimal pairs relative to separate full views is 15.69% for ML-KEM-768 and 11.88% for ML-KEM-1024. Both are zero at 128 bytes. The primary analysis weights each possible source equally. [All cases](runs.csv) · [Summary](results.txt) · [Independent optimization checks](independent.txt)
- **Limit** — Pairing exposes a peer key identifier and increases bytes delivered to each paired endpoint. Enforce disclosure rules first. A common ciphertext remains linkable. Independent unicast, payload deduplication, or routing that depends on the group calls for a different model. The measurements do not establish production traffic savings, sender authentication or native ML-KEM CMS support.

## Reproduce offline

Use Python 3.12.16 with assertions enabled from this directory. The main study and proof checks use the standard library. The commands below write new files and compare them with the saved outputs.

~~~sh
python -B study.py > replay.csv
cmp replay.csv runs.csv
( python -B oracle.py && python -B clique_check.py && python -B boundary.py && python -B lengths.py && python -B report.py ) > summary.txt
cmp summary.txt results.txt
~~~

Each runs.csv row names the graph, numeric root, BFS neighbor order (0 ascending, 1 descending), ML-KEM parameter, payload in bytes, standalone byte-hops, optimal pair savings and optional exact savings for groups up to four. The last column is filled for primary Abilene and Nsfnet cases only. Empty means uncomputed. The routing solver reports values, without selecting a production delivery plan. Group membership in the replay is unrestricted up to the stated size.

For the optional synthetic measurements use Linux, OpenSSL CLI 3.5.10 and Python cryptography 50.0.0. Use a private, disposable working directory. These research scripts create unencrypted temporary private keys and remove them on normal exit. Never use real credentials, retain interrupted test directories or expose the reader to external inputs. The Python code cannot guarantee key erasure. The native CLI did not create ML-KEM CMS in this environment. The synthetic encoder uses cryptography, the second reader uses CLI decapsulation and shared Python symmetric primitives. Native command output can differ by version.

~~~sh
python -B measure.py > fresh.csv 2> fresh.txt
cmp fresh.csv sizes.csv
cmp fresh.txt verification.txt
python -B controls.py > native.txt
cmp native.txt control.txt
~~~

For independent optimization checks see [data provenance](data/README.md). With a local copy of the pinned graphml directory, NumPy 2.3.5 and SciPy 1.17.0, run the following. The wider run checks all baselines, 1,440 pair optima and 480 cap-four optima. Omitting the last option gives a shorter solver check.

~~~sh
python -B crosscheck.py /path/to/graphml --wide > comparison.txt
cmp comparison.txt independent.txt
~~~

To build the paper run pdflatex twice on paper/main.tex with the job name Tree-Views. The bibliography is embedded. SHA256SUMS covers the published files in this directory other than itself. Check locally with sha256sum -c SHA256SUMS.

## Attribution

[MIT](LICENSE) applies only to original Python code. The paper is credited to Edgar Uribe and is outside the code license. Network data are adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and retain separate attribution. Cite both the paper and the original dataset for reuse of the network study.
