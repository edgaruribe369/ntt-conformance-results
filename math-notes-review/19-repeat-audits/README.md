# When Should a Restore Drill Revisit the Same Records?

Edgar Uribe · Working paper 19 · 23 December 2026 · AI-assisted, pending author and independent review

[21-page paper](main.pdf) · [LaTeX](main.tex) · [Two prior-work searches](PRIOR-WORK.md) · [Research program](../RESEARCH-PROGRAM.md) · [Verification](../verify-repeat.py) · [BibTeX](https://github.com/edgaruribe369/ntt-conformance-results/blob/main/papers/cite/Repeat-Audits.bib)

**A recovery team can miss a different failure on each date while its archive totals stay exactly the same.** The paper studies how to choose inspection lists and what evidence a retrospective report should keep. An authentic older generation counts as stale even when its bytes decrypt correctly.

## Try the incomplete-report diagnostic

From this directory, using Python 3.12 with assertions enabled, run

```sh
python3 -B diagnose.py examples/totals.json
```

In the [example](examples/totals.json), one archive has one failure and another has four on each date. The other eight have none. The dates could share all or none of the same failed identities. The tool returns the two extreme histories consistent with the counts. The worst difference favors independent draws by 2,174.55 misses per million campaigns. The other extreme favors the coordinated calendar by 1,589.97.

Add `"persistent": true` or `"persistent": false` to a **copy** of the JSON if an independent source establishes whether at least one failed record is common to both dates. Omit that field when unknown. Use aligned, complete failure totals for the entire inventory. Partial drill counts do not qualify. No names, keys or archive connection are needed.

| What the retrospective report retains | Types of 80-record reports | Types compatible with opposite rankings | Types with uncertain numerical gap |
|---|---:|---:|---:|
| Aligned counts only | 192 | 157 | 164 |
| Counts and one bit for any persistence | 354 | 0 | 114 |
| Counts and the exact number persistent | 560 | 0 | 135 |

These are counts of possible reports after relabeling, with different denominators at each level of detail. One bit suffices to rank these two strategies given the counts. It still takes work to match identities to obtain that bit. The ranking describes completed histories. Do not infer future persistence from two clean reports.

## Choose a schedule under a stated assumption

For ten archives of eight records each, assume five failed records per date, three tokens per opening, one per check, at most five checks per archive and 65 tokens per date. The next table gives worst misses per million campaigns under the stated minimum persistence. The histories are fixed before any inspection draws.

| Minimum persistent failures | Coordinated calendar | Independent draws |
|---:|---:|---:|
| 5 | 3.17 | 2,206.33 |
| 4 | 27.36 | 2,206.33 |
| 3 | 248.96 | 2,206.33 |
| 2 | 897.46 | 2,206.33 |
| 1 | 1,972.48 | 2,206.33 |
| 0 | 3,764.61 | 2,206.33 |

The calendar is optimal in the frozen case. Its four intermediate results are achievable bounds. With unrestricted changes, independent one-date optima are minimax. The large calculation uses [all 718 history classes](large.csv). These frequencies scale exact model probabilities. They do not estimate service incident rates.

```sh
python3 -B design.py rotate80 --seed 19
python3 -B design.py fresh80 --seed 19
python3 -B design.py robust --seed 19 --events examples/pending.json
python3 -B design.py robust --seed 19 --events examples/detected.json
python3 -B design.py robust --seed 19 --events examples/inconsistent.json
python3 -B design.py robust --seed 19 --events examples/clean.json
```

The first two schedules cover the 80-record fixture. The others use four archives of four, three failed records on each date, setup two, cap three and budget 11. Slots and dates start at zero. Each event is a JSON array `[date, slot, "current" or "stale"]`. Exact duplicates are harmless. Inconsistent or missing evidence cannot yield a clean report. The caller must verify the source, snapshot and campaign before passing events. Public seeds serve replay only. If a source reacts to the schedule, these guarantees no longer apply.

## Test a stability assumption

In the 16-record fixture, allow the failure set to change with probability at most $\beta$, independently of the inspection draws. Even complete replacement is allowed on those occasions. A 5% worst mean miss target is attainable exactly for $\beta\le8/45$. The [frontier](frontier.json) contains both schedule and lower-bound certificates.

```sh
python3 -B gate.py 2 --dual --seed 19 --change 1/5
```

This hypothetical policy issues a plan exactly when **all** of a fixed number of prior paired censuses showed no identity change within their pair. The program assumes this screen passed for the example draw. It takes a window length, not census data. The first output describes an optimal plan for the joint event of issuance and a miss. The separately labeled fixed-robust output describes a comparison rule with an independent fallback. The historical and future pairs must be independent draws from the same law conditional on the specified failure counts.

With two prior censuses the optimal worst joint risk is about 3.40%. This gives no uniform 5% conditional guarantee after issuance. Even an arbitrarily long run of stable pairs can occur under a changing law. Reporting only joint misses can reward frequent deferral.

## Verify the evidence

Keep [Paper 14](../14-restore-audits/) beside this directory for its exact game solver. From the mathematics collection run

```sh
python3 -B verify-repeat.py
```

The offline suite needs only the standard library. It verifies the collection manifest, proof calculations, thresholds, observations and examples. Run it from an unmodified checkout. To rebuild the PDF use `tectonic main.tex` here. A rebuild may change PDF metadata and therefore its checksum.

| File | Role |
|---|---|
| [overlap.py](overlap.py) and [proof](overlap.tex) | Discrete moment criterion, constructive sampling rule, enumeration of 1,014,740 sample pairs and 1,827 exact games |
| [static.py](static.py) and [proof](static.tex) | Multi-date packings, frozen inventory bounds and selective report omissions |
| [paired.py](paired.py), [large.py](large.py) and [curves.csv](curves.csv) | Two-date probability formula and exact clustered comparisons |
| [independent.py](independent.py) | Second calculation using actual masks, explicit permutations and inclusion-exclusion |
| [diagnose.py](diagnose.py) and [proof](reports.tex) | Exact risk differences from aligned totals, with or without a persistence bit |
| [frontier.py](frontier.py), [plot.py](plot.py) and [gate.py](gate.py) | Nine linear segments, probability cutoff and optimal plan after a mandatory screen |
| [design.py](design.py) and [examples.py](examples.py) | Manifest creation, 1,024 partial report sets and 672 issued schedule checks |
| [lab.py](lab.py), [analysis.py](analysis.py) and [check_draws.py](check_draws.py) | Encrypted fixture, deterministic replay, unrestricted disjoint enumeration and sampling follow-up |

### Fresh encrypted run

In a separate environment with [the tested versions](observations/versions.json), including Python 3.12.14 and `cryptography==50.0.2`, choose an unused output directory outside the checkout. For example, on macOS or Linux run these commands from this directory.

```sh
run_dir=$(mktemp -d)
python3 -B lab.py "$run_dir/trial"
python3 -B analysis.py "$run_dir/trial"
```

This builds 2,336 synthetic records over two logical dates in temporary SQLite storage, wraps and rewraps their keys, closes the writer and checks the generations through authorized read-only restores. It uses one host. Archive openings are modeled costs. No external accounts, production data, network latency or key destruction are part of the test. The database is temporary. Only counts, timings and software versions are retained.

[Small observations](observations/small.csv) and [large observations](observations/large.csv) record one row per campaign. Field `h` is a history index, not the overlap. Indices 0–42 follow [curves.csv](curves.csv). Indices 43–48 use the first worst calendar history in [large.csv](large.csv) under each cumulative replacement cap. The remaining fields give method, trial, modeled openings, total checks, stale reads on dates zero and one, and elapsed nanoseconds. Timings cover retrieval, validation and reconciliation. Fresh encryption material and measured timings vary.

**The recorded run included an unexplained deviation.** Across 20,032 campaigns and 258,171 reads, 1,501 campaigns missed all planted failures. The disjoint arm missed 260 times against an expectation of 219.19. A post hoc sampler-only follow-up missed 6,819 times in 86,000 trials against 6,849.65 expected. Both results remain in the analysis. The second experiment used the same sampling code. Neither run measures production reliability or establishes rare-event probabilities empirically.

These studies extend [Paper 14](../14-restore-audits/main.pdf) and [Paper 18](../18-delayed-counts/main.pdf). Original motivations were [Anthropic Note 204](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy/README.md) on testing and [Note 14](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000014-standards/README.md) on executable specifications. The review found substantial prior work on sampling, moment tests and inspection games. No priority claim is made.
