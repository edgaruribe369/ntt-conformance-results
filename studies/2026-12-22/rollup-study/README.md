# When 50% is right and half the labels are wrong

Edgar Uribe · Offline dashboard audit · MIT for original code

A dashboard can report the right share of hybrid sessions even when it mislabels individual sessions. Count discrepancies in both directions and show missing evidence separately.

## Try four synthetic sessions

Use Python 3.10 or newer with the standard library. No network connection is needed.

~~~sh
python3 -B rollup.py demo.jsonl
python3 -B rollup.py --scenarios demo.jsonl
python3 -B -m unittest -v test_rollup
~~~

Each input row represents one resumed session. Supply a unique, opaque string `id`, a `dashboard` label of `hybrid` or `classical`, and the current numeric group in `current_share`. This example recognizes 4588 (X25519MLKEM768) and 29 (X25519). Missing, null and unmapped shares stay unknown. Do not put keys, tickets or client addresses in this file. The output contains counts and percentages only.

In the example the dashboard and fresh observations both count two hybrid sessions. One session is incorrectly labeled hybrid and another incorrectly labeled classical. The net error is zero percentage points. Two of four labels disagree.

## Lab result

[The recorded comparison](scenarios.csv) models a dashboard that carries the initial measured group forward. It uses a balanced lab design with 256 resumed sessions and 256 linked initial sessions. The lab measured the groups. The stale dashboard policy and missing observations are simulations.

| Simulated current evidence removed | Unknown | Known over / under | Hybrid share | Net error in percentage points | Mismatched labels |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 0 | 64 / 64 | 50% | 0 | 50% |
| Changes to hybrid | 64 | 64 / 0 | 25–50% | 0 to +25 | 25–50% |
| Changes to classical | 64 | 0 / 64 | 50–75% | −25 to 0 | 25–50% |
| Both kinds of change | 128 | 0 / 0 | 25–75% | −25 to +25 | 0–50% |
| All | 256 | 0 / 0 | 0–100% | −50 to +50 | 0–100% |

To regenerate the CSV when the original paired records are available, run `python3 -B rollup.py --lab --scenarios ../tls-study/new-runs/observed.jsonl`. The lab reader joins on client, server, first and second configuration and pair number. It requires both slots and a measured initial group. It never substitutes endpoint labels for a missing current observation. The four-row example is synthetic and runs without those records.

## How to read the output

For N resumed sessions let D be the dashboard hybrid count, H the observed hybrid count and U the unknown count. The possible hybrid fraction is **[H/N, (H+U)/N]**. Each unknown could contribute zero or one, so the endpoints need no missing-at-random assumption. Subtracting the upper and lower fractions from D/N gives the net error interval. Multiply by 100 for percentage points. If E is the sum of known overcounts and undercounts, the mismatch fraction is **[E/N, (E+U)/N]**. These are separate worst-case ranges, not statistical confidence intervals. Exact error fields stay blank when U is positive.

For a minimum coverage target, compare the lower bound with the target. If only the upper bound reaches it, report insufficient evidence. Always retain the mismatch metric even when aggregate coverage meets the target. This assumes a complete roster of resumed sessions, accurate linkage and trusted observed group identifiers. Missing whole sessions cannot be detected from a roster that omits them. A current group is a narrow measurement. It does not certify overall session security, establish a product defect or estimate production incidence.
