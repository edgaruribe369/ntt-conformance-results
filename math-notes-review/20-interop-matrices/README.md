# Can a Missing Interoperability Report Be Recovered?

**Paper 20 · Edgar Uribe · 23 December 2026 · Working paper pending author and independent review**

[Paper, 17 pages](main.pdf) · [LaTeX](main.tex) · [Prior work, two passes](PRIOR-WORK.md) · [Five-interface lab](lab/) · [Full offline check](../verify-interop.py)

A release engineer has 25 route counts, each between 0 and 64. Can an incomplete export still establish that every route met its limit? We use 28 sums over subsets of writers and readers. Any 25 surviving sums recover the table. With only 24, a decision may still be possible even when several tables fit.

In a local AES-256-GCM exercise all 1,600 authenticated reads returned the exact original bytes. Different application version floors deliberately excluded 306 of them. The counts measure that policy, with no evidence here of a library failure. Two Node APIs share a runtime. These are five interfaces with overlapping dependencies.

## Try the recovery tool

Use Python 3.11 or newer with assertions enabled from this directory. The offline checks use the standard library.

```sh
python3 -B reports.py encode examples/matrix.json --bound 64
python3 -B reports.py recover examples/three.json
python3 -B reports.py recover examples/four.json --ordered --max-per-route 25
```

The last example exits 2 because there are several possible tables. A missing WebCrypto to CryptoKit count could be anywhere from 18 through 64 under the ordering constraint. A cap of 25 is undecidable here. At 20 the decision is already negative because another route has 24 exclusions. An unresolved decision calls for more evidence. Use `--ordered` only if every reader sees the same cases for a writer and the policy guarantees nested exclusions in column order. Seeing sorted counts once is insufficient.

## Collect a campaign with SQLite

```sh
tmp=$(mktemp -d)
python3 -B collect.py pack lab/observations.csv "$tmp/run" --bound 64 --campaign demo
python3 -B collect.py recover "$tmp/run" --bound 64 --campaign demo --omit 5
```

For a custom export supply a CSV with header `writer,reader,case,miss`. Writer and reader IDs are 0 through 4. Include each case ID from 0 through B−1 once for each pair, with binary miss flags. Set the bound to B. The [collector](collect.py) validates coverage before applying [SQL](counters.sql). It writes seven files with four counters each. To use ordered batches, pass `--ordered` on both commands. Store batches separately if a single storage failure is meant to remove only one. Campaign labels are consistency checks. Authenticate the reports separately.

## What the guarantees cover

| Assumption | Result |
|---|---|
| Any three sums missing after aggregation | All 3,276 maximal minors are nonzero, checked by two methods. |
| At most one sum wrong and at most one missing | Use `--repair-one` under that error bound. The tests cover all 784 placements including no erasure. |
| Four sums missing, 64 cases per route | 11,137 of 20,475 loss sets work for every bounded table. With nested policies the number is 15,633. |
| Four sums missing, this particular table | 937 ambiguous sets without ordering, 355 with ordering. At cap 25, 632 of the 937 still force a negative decision. |
| One of seven selected groups lost | Every table through B = 243 is recoverable, or B = 520 with a separate ordered design. These optima hold for this matrix and equal groups of four. |

The design spends more updates than a conventional row and column checksum. The guarantee concerns missing counters after complete collection. It cannot account for missing original tests, authenticate arbitrary changes, or survive the loss of all seven files.

## Reproduce the results

Run `python3 -B ../verify-interop.py` in a checkout of the full collection. It first checks the collection manifest. For a standalone directory run the following.

```sh
for task in lab/verify systematic batches independent cover_check study test_reports
do
    python3 -B "$task.py" || exit 1
done
tectonic main.tex
```

[Independent elimination](independent.py) checks every entry of [the loss table](losses.csv). [Batch optimization](batches.py) and [a separate cover search](cover_check.py) check both thresholds. [Decision analysis](study.py) replays [all 65 caps](decisions.csv). [The systematic alternative](systematic.tex) uses [a separate finite search](systematic.py) with protected margins. See [the lab guide](lab/README.md) to rerun the encryption operations on macOS with fresh synthetic inputs. The offline checks verify the saved evidence, without repeating those operations.
