# When Does Restart Feedback Save Nonces?

**Working paper 25 · Edgar Uribe · 23 December 2026 · AI-assisted draft pending author and independent review**

[Paper, 13 pages](main.pdf) · [LaTeX](main.tex) · [Two literature searches](PRIOR-WORK.md) · [Planner](planner.py) · [Codebook](messages.py) · [Offline checks](verify.py)

In [Paper 21](../21-nonce-reservations/) feedback about exchangeable interruptions could not lower the worst reservation. Here at least one execution lane is guaranteed able to complete a grant in **both** waves. Its identity is unknown. That correlation changes the value of labeled reports.

For 16 lanes and a target of 1,024 completions, a fixed plan needs 16,384 positions. Timely labeled receipts reduce this to 4,096. With four late reports the budget is 6,144. A fifth raises it to 6,784. Reporting only the number of successful lanes loses the entire advantage.

## Run the exact planner

Run from this directory with Python 3.11 or newer. The planner, codebook and verifier use only the standard library.

```sh
python3 -B planner.py 16 1024 4 --report '++????----------'
python3 -B messages.py
python3 -B verify.py
```

The three positional arguments give the lane count, target and maximum number of reports still missing at the barrier. In the optional report use `+` for a fully completed first grant, `-` for no credited output and `?` for a pending receipt. The quoted example sends 768 to each visible success and 640 to each pending lane. It sends zero to known failures. Each pending lane needs its own smaller fallback because, if it is the common completing lane, its first grant must already have succeeded.

The planner also returns a worst report and its response. [frontier.csv](frontier.csv) lists costs for five lane counts, three targets and every delay limit. The threshold calculation takes logarithmically many comparisons in the lane count. Producing the grant vectors takes linear space. The large arithmetic examples are planning calculations only.

## Check the information requirement

At nine lanes, target six and complete reports, one initial position per lane and nine additional positions attain the optimum. Exactly **246** distinct outgoing messages suffice and are necessary. The [codebook](messages.py) uses a shared ordering and maps each nonempty nine-bit success mask to one label. The offline verifier checks all 511 masks and 30,135 incompatible report pairs. A byte covers only the label. Protect lane order, campaign identity, freshness and message integrity separately.

## Repeat the local experiment

Use a POSIX host with Python's `cryptography` package, SQLite WAL support and room for sixteen concurrent child processes. The lab generates disposable test keys and data internally. The output folder must be new.

```sh
python3 -B lab.py new-trial
cmp data/observations.csv new-trial/observations.csv
tectonic main.tex
```

Each of two campaigns produced identical [observations](data/observations.csv). A campaign runs 35 trials with 820 processes, 706 controlled exits and 30,751 exact AES-256-GCM round trips. Every worker must encounter a deliberate parent-held write lock, then acquire a disjoint range through an immediate transaction before any work. The parent audits every range after reopening the database. Rows 7 and 8 by zero-based trial ID show identical reports with different actual progress. See [versions](data/versions.json), [trial schedule](cases.py) and [laboratory source](lab.py).

## Conditions for using the result

The guarantee requires two synchronized decisions, binary completion, an overlap guarantee valid even at the requested grant sizes and interchangeable distinct work units. Extra completions are allowed. Delayed work remains available even before its receipt becomes visible. A lane that was only statistically likely to survive cannot justify this rule. One successful lane in each wave separately does not ensure overlap.

The model charges every committed range, including those abandoned entirely. It permits no reuse or rollback. It does not change mode-specific limits on key use. These are local process tests on one host with a live coordinator. Power loss, distributed failover, transaction interruption, production availability and the performance cost of waiting remain unmeasured.
