# Hiding Object Order in TLS Record Streams

Edgar Uribe · Working paper · 22 December 2026

[PDF](Record-Order.pdf) · [Full manuscript in LaTeX](paper/main.tex) · [BibTeX](../cite/Record-Order.bib) · [RIS](../cite/Record-Order.ris) · [Companion study on pooled replies](../pooled-replies/)

Suppose someone already knows which signed files you will fetch. Can they learn which one you needed first? This paper assumes the observer sees the ordered lengths of server application records and has no indication of where each reply ends. The goal is identical length sequences in distribution across every ordering of the same collection, counting repeats. Timing, packetization, requests and visible flush markers are outside this guarantee.

Build the 15-page paper by running `pdflatex main.tex` twice in the `paper` directory. The repository snapshot includes the full source and mathematical checks.

## What changes the answer

- For independent choices at each fixed-size block, one deterministic encoder can match or improve the expected byte cost on every block. The optimum uses a repeated unit with a shared integer remainder. [Search and framing code](frames.py)
- A single public choice for a whole session can lower the maximum expected overhead across sizes. On 113 certificates the best fixed unit had a peak of **35.97%** above direct transmission. With a 40% ceiling on every realization, a mixture of 17 units achieved **25.09%**. The workload must be independent of the choice. This objective differs from average bytes. [Exact certificates](policies.json) · [Verifier](game.py)
- For the stationary optimum, merging records across unreachable boundaries saves a bounded number of bytes per uninterrupted stream. With one certificate per flush, the entire saving for this catalog is 22 bytes. [Limit calculation](compact.py)
- Average costs improved by 1.05–2.55% over the best power-of-two unit on the four fitted collections. When chosen on the earlier half and applied to later entries, two comparisons improved and two worsened. [Audit](audit-results.json) · [TLS measurements](replay-results.json)

## Run locally

Use the [pinned packages](../requirements.txt) and keep the sibling project folders together. The reference environment was Python 3.12.16. From this folder the mathematical checks require no downloads.

```sh
python3 -B game.py > local-game.json
cmp local-game.json game-results.json
python3 -B audit.py > local-audit.json
cmp local-audit.json audit-results.json
python3 -B compact.py > local-compact.json
cmp local-compact.json compact-results.json
```

Use `python3 -B game.py --solve > local-policies.json` to propose new bases with SciPy. The default verifier uses the archived weights and checks every inequality with rational arithmetic. A numerical solver can choose a different optimal basis. Use `python3 -B plot.py` to regenerate the figure.

### Repeat the signed-payload experiment

The first command retrieves 17 public files pinned by commit and SHA-256 in [sources.json](sources.json). Omit the download flag if they are already in the local data folder. These files remain under their upstream terms. No changes are made to any trust store.

```sh
python3 -B corpus.py --download > local-corpus.json
cmp local-corpus.json corpus-results.json
python3 -B replay.py > local-replay.json
cmp local-replay.json replay-results.json
```

Both scripts also accept `--data` with an alternate directory. The TLS script imports [wire.py](../tls-padding/wire.py) for an authenticated in-memory TLS 1.3 connection. It generates fresh lab keys, signs the original frames with Ed25519 and ML-DSA-65 in one condition, and verifies the transmitted bytes. Version strings are included in the output and may differ elsewhere. The run measured 221,832 records on controlled streams. It tested known block boundaries at the receiver. It did not sample customer traffic or measure latency.

The [inventory](corpus-results.json) includes all 113 Certifi certificates and 16 historical Sigstore root files. The pinned parser warns about a nonpositive serial number in historical material. Three SHA-1 self-signatures were excluded from self-checks but their certificates were kept for sizing. The historical threshold checks are limited to this pinned archive. The fixture reader is unsuitable for live trust decisions.

Please credit Edgar Uribe and the specific paper section when citing this work. The MIT license covers the original Python code. The paper, figure and LaTeX are separate works.
