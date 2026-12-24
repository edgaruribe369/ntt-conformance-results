# How Many Counters Choose an Encrypted Storage Layout?

**Paper 28 · Edgar Uribe · 23 December 2026 · AI-assisted working paper pending author and independent review**

[Paper, 11 pages](main.pdf) · [LaTeX](main.tex) · [Two literature checks](PRIOR-WORK.md) · [Tool](layout.py) · [Computed layouts](layouts.csv) · [Encrypted SQLite trials](observations.csv)

A query pays once for each authenticated chunk it touches. Can a team discard individual query histories and still choose a cheapest layout later?

For the 128-page model with maximum chunk width 16, **1,799 fixed rational linear measurements** suffice to choose a cheapest partition at any prescribed count from 10 through 113. Under the paper's model fewer cannot suffice, even for one of these counts. One more scalar recovers all prices for a chosen count. A second transfers prices to all other counts.

The guarantee covers unbounded integer workloads with arbitrary query sets and fixed per-page and per-chunk prices. It does not measure encoded bytes or confer privacy. Short logs or restricted workloads may need less space.

## Try the tool

Use Python 3.11 or later with assertions enabled in a full checkout. The input columns are `query,start,end` for half-open page intervals. Each file has its own query identifiers. Never split a query across files. The script combines repeated reads into a set of pages per query.

```sh
t=$(mktemp -d)
src=../26-range-contracts/trace
python3 -B layout.py rank 128 16 16
python3 -B layout.py summarize 128 16 16 transfer "$src/fit.csv" "$src/shift.csv" > "$t/prices.json"
python3 -B layout.py choose "$t/prices.json" 16
python3 -B layout.py choose "$t/prices.json" 32
python3 -B verify.py
```

The pooled result uses 11,516,304 encrypted bytes at 16 chunks and 6,964,384 at 32. These are training totals. The held-out queries are absent from this report. The included `all` designs explicitly train on every group and serve only as a retrospective benchmark.

The three numeric inputs to `summarize` are page count, maximum pages per chunk and reference chunk count. The default charges are 4,096 bytes per page and 16 per touched chunk. Use `--page-bytes` and `--tag-bytes` when building the report to change them. Only use reports from trusted local sources.

| Mode | Cheapest layout at a specified count | Exact bytes |
|---|---|---|
| `choice` | All feasible counts | Unavailable |
| `prices` | All feasible counts | Reference count only |
| `transfer` | All feasible counts | All feasible counts |

The output reports null when a byte total is unavailable. The tool always builds the complete transferable list of reduced weights. At budgets where some intervals cannot occur, [the rank calculation](ranks.csv) can give a smaller minimum than this implementation uses. The planner has no extra all-range overhead constraint.

## Live verification

Run `python3 -B lab.py` for fresh test keys. It uses the [read-only SQLite harness from Paper 26](../26-range-contracts/trace/), including its compiler, SQLite and Python cryptography requirements. No credentials, production data or network are needed. All 14 layouts run with three cache policies. Full-query reuse is the model. A one-chunk cache has the same byte cost on these nondecreasing reads. Reopening on every call is a comparison.

At 16 chunks, pooled planning saved 43.97% against equal widths over the two training groups. The holdout saved only 0.73%. Equal 32-chunk storage beat the pooled 16-chunk plan on training bytes, with more authentication calls. Choose a metadata budget and a cache policy before comparing designs.

The offline verifier checks rational ranks on small examples, an independent modular calculation at all 121 feasible counts for the live fixture, decoder decisions, counterexamples and cache accounting. It requires the companion traces. The experiments measure ciphertext input and authenticated opens, with no performance claim about a deployed database.
