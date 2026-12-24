# Can One Cache Meet Every Proof Budget?

**Paper 27 · Edgar Uribe · 23 December 2026 · AI-assisted working paper pending author and independent review**

[Paper, 14 pages](main.pdf) · [LaTeX](main.tex) · [Two prior-work checks](PRIOR-WORK.md) · [Finite planner](contracts.py) · [All-size planner](universal.py) · [Verification](verify.py)

A signed archive advertises a bandwidth bound at each batch size. Each row can be reproduced with a 64-entry digest cache. Can the verifier meet all those promises with **one** 64-entry cache chosen before the batch size is known?

On the [441-entry public manifest](manifest.txt), the answer is no. Six separately valid limits need **139 slots** together. Matching the separately optimized limits at **all 441 sizes needs 145 slots**. At 32 bytes per digest those caches occupy 4,448 and 4,640 bytes. They exclude the signed checkpoint, the layout description and working memory.

This study addresses the final open question in [Paper 24](../24-archive-proofs/main.pdf) under that paper's fixed binary interval convention. It derives a polynomial algorithm in archive height and number of promises. A second method handles all sizes without enumerating them. For a power-of-two archive with height h the maximum ratio of required fixed storage to the separate budget is h/2 − log₂ h + O(1).

## Plan an installation

Use Python 3.11 or later in this folder. The planners and offline checks use the standard library.

```sh
python3 -B contracts.py example.json --expand
python3 -B universal.py 441 64
python3 -B universal.py 441 64 --slack 16
python3 -B universal.py 441 64 --slack 17
python3 -B verify.py
```

The [example](example.json) takes an archive width and a list of triples. Their fields are a number of distinct records, a maximum helper count and a mode. The mode `exact` covers exactly that number of records and `upto` covers every size through it. A full exact-size query needs zero helpers, since every record is supplied. A full up-to-size contract also covers all smaller requests.

The [expanded result](solution.json) gives each promise's separate storage minimum, its bound under the common cover, a minimizing threshold, and the chosen interval widths in order. A positive unsplit tail is the last imperfect interval. Each split count at position t counts perfect blocks of height t+1 that must be divided. The optional expansion is limited to 65,536 digest slots.

For `universal.py` the second argument is how many slots the **separate** benchmark planner may use for each batch size. Slack allows that many **additional helper digests** in each comparison. With 64 slots available, slack 16 falls short because it needs 66 slots. Slack 17 needs only 62 slots. This allowance adds up to 544 bytes to a row's helper budget and can be too generous for singletons. Use an explicit menu when small responses must stay small.

The model fixes the cover across requests. Each block is a disjoint interval in a recursive split at the largest strictly smaller power of two. An operator should reserve additional space for trust anchors, refresh traffic, indices and record bytes. A layout change that must preserve every existing boundary can cost more. In this fixture, retaining the six-promise boundaries while extending to every size needs 154 slots.

## Repeat the local signature test

Install Python's `cryptography` package and Node.js. Use a fresh output directory.

```sh
python3 -B lab.py new-trial
cmp new-trial/observations.csv evidence/observations.csv
```

Python signs a test checkpoint with an ephemeral P-256 key. Node verifies it and the installed covers. For each of five layouts it then verifies one maximizing set at every exact batch size through 441. Two local runs produced matching counts for 2,205 batches each with 487,305 requested record appearances and 9,663,488 helper bytes. The driver supplies the public records to the verifier in memory for indexing. The receipt is a synthetic test, with no claim of owner endorsement, release freshness, network timing or production behavior.

- [Evidence](evidence/observations.csv) and [runtime versions](evidence/versions.json) contain no private keys. Offline checking reproduces the counts. The live command repeats the signature operations.
- [contracts.csv](contracts.csv) lists up-to-size bounds. [slack.csv](slack.csv) gives both storage requirements at 33 allowances. [large.csv](large.csv) contains formula evaluations, including hypothetical sizes through height 128.
- [study.py](study.py) produces maximizing requests and tables. [verify.py](verify.py) compares with exhaustive small covers, an independent integer optimizer and a second calculation of each proof maximum.
- [manifest.txt](manifest.txt) and [verify.cjs](verify.cjs) retain Paper 24's exact fixture and verifier for comparability. The [frozen source](https://github.com/edgaruribe369/ntt-conformance-results/blob/74ebded4a494abfbba4c314541b08f58bf57b048/math-notes-review/SHA256SUMS) predates this study. Compile the manuscript with `tectonic main.tex`.
