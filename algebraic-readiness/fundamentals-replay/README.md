# Gate and evidence algebra: measured-matrix replay

**Edgar Uribe. Original research code MIT.** All rollout, missingness, event cost and test cost quantities are modeled. The input classifications come from a local OpenSSL 3.5.10 synthetic certificate experiment, assigned uniformly to 14 selected declared public microservice edges. No deployed app is tested and no cryptanalysis or vulnerability claim is made.

## Inputs and independent oracle

Run `python3 -B fundamentals-replay/replay.py --migration migration-readiness --prior fundamentals-prior/verify.py > replay.repeat.json 2> replay.repeat.log` from the workspace, then compare both outputs to the bundled results. Standard library only, no network. The source input file hashes are in results.json. The public manifest metadata are pinned to commit 097f332bca595d1fa12c1550cf993467bbf5dab3. The original prior verifier's results reproduced byte-for-byte.

The 10 services have two independent three-phase axes (key exchange and server authentication) and four transitions each, yielding 40 events. The availability-safe physical base requires endpoint first transitions before the other endpoint's second transition in each axis; the measured baseline availability agrees exactly. It retains 686 projected edge-cells (49 per edge). The independent oracle enumerates 7,727 legal phase vectors per axis, yielding 59,706,529 physical ideals. It scans those vectors to construct and verify each local tuple's componentwise maximal continuation. Comparing candidate gates to these maxima exactly counts achievable future rows *without exit-set calculations or min-cut*. The maxima separately agree for all 686 rows with the exit-antichain reduction.

Reduced exit-set sizes 0/1/2/3/4 have counts 14/112/280/224/56. Terminal rows have empty exit sets and cannot be hidden by scheduling more transitions.

## Modeled missingness and structure

Withhold policy evidence when the first 8 bytes of SHA256(UTF8(Python f-string `f'{u}>{v}:{c}'`)), interpreted big-endian, modulo 100 are below the nominal mask percentage. Here c is the Python integer tuple of four local phases. Availability remains completely observed. The same mask is applied to K, A and joint policy at levels 0,5,10,20,25,50%. Masking is independent of measured pass/fail status.

Force closure of singleton hard-failure exits, remove already-hit rows, remove known hard strict supersets, and aggregate duplicate residual unknown antichains by adding per-row costs. Original receipt identities are retained to check returned plans. Greedy covers are not claimed minimal.

Complete evidence forces all 10 first transitions for either individual axis and all 20 for the joint policy, leaving no residual hard rows or unknowns. The complete-evidence problem is simple closure, not a compelling case for branching. At 5% joint mask, 11 unknown rows survive; 7 have incomparable minimal exits, no residual multi-exit hard rows, and the greedy cover has size 9. This is a genuine single-cut representability boundary under the stated theorem. Higher masks produce non-singleton hard rows too. The refined exact boundary in fundamentals-core recognizes whether the full forced core meets every hard row; the original singleton-hard premise alone is not sufficient to classify those masks.

The stronger mandatory core (union of common predecessor closures for all hard rows) equals singleton closure in all 18 examined policy/mask profiles. Extra hard-implied unknown rows beyond core-hit are absent at exact joint 0/5/10/20%; later refinements can remove 1 and 9 additional joint rows at 25/50%, respectively. The structural-only reported covers omit this additional simplification.

## Exact whole-graph results

Event costs first=4, second=9; uniform receipt prices 1,5,20 (at 20% only price 5). All are arbitrary abstract additive units, not measured time or labor.

| Mask | Unknown observed withheld | Forced events | Residual unknown | Greedy cover | Optimistic gates | Strict gates |
|---:|---:|---:|---:|---:|---:|---:|
| 0% | 0 | 20 | 0 | 0 | 1,048,576 | 1,048,576 |
| 5% | 33 | 20 | 11 | 9 | 1,048,576 | 25,200 |
| 10% | 60 | 19 | 20 | 11 | 1,179,648 | 7,168 |
| 20% | 112 | 16 | 39 | 13 | 1,419,264 | 0 |

The independently enumerated pairs after safe terminal prefilter are 1,048,576; 1,048,576; 1,310,720; and 2,662,400. Each count agrees with sum-product elimination (widths 4,8,8,8; table entries 334,1199,1435,1815). Optimistic counts can rise when known failure evidence is removed. At 20%, a missing terminal receipt makes strict certification impossible. These are modeled alternative counts, not probabilities.

| Mask | Receipt price | Optimal cost | Prerequisite cost | Pending receipts | Cut calls |
|---:|---:|---:|---:|---:|---:|
| 0% | 1/5/20 | 80 | 80 | 0 | 1 each |
| 5% | 1 | 91 | 80 | 11 | 512 |
| 5% | 5 | 124 | 89 | 7 | 512 |
| 5% | 20 | 152 | 152 | 0 | 512 |
| 10% | 1 | 98 | 80 | 18 | 2048 |
| 10% | 5 | 141 | 116 | 5 | 2048 |
| 10% | 20 | 161 | 161 | 0 | 2048 |
| 20% | 5 | 163 | 143 | 4 | 4608 |

Each objective agrees with direct enumeration. At 20%, 8,192 assignments are visited before pruning. All selected pending receipts in these fixed price cases happen to pass in the hidden measured table, but no future test is assumed to pass; any pending plan is conditional. These price cases do not identify every Pareto point; weighted polynomial support contains all represented cost pairs and its nondominated subset is the frontier.

The fixture doesn't establish production TLS connectivity across these edges, completeness of dependency inventory, cross-provider interoperability, actual rollout or test labor, or a realistic model of missingness. Worst-case branching remains exponential. Input data and parent reference code must be supplied at the exact referenced artifact version to reproduce outside this workspace.

## Conditional-receipt negative control

Run `python3 -B fundamentals-replay/receipt_control.py > control.repeat.json` and compare to `receipt_control.json`. Retain the same 10% mask and price 1. Increase the lexicographically first unforced first-stage event, adservice/K1, from cost 4 to a deliberately extreme modeled cost 1,000. The conditional optimum drops that event and costs 101 (85 prerequisite plus 16 pending receipts). Revealing all 16 held measured classifications yields **two failures**; the gate is not certified. Re-optimize after revealing these receipts and introducing failed rows as hard obligations: cost 1,080 (1,076 prerequisite plus four pending receipts), now including adservice/K1. Both optima match the independent enumeration. The remaining pending receipts happen to pass in the original fixture but must still be confirmed. The extreme cost is a deliberate synthetic stress of conditional evidence semantics, not an industry estimate.

The refined-core computation is independently repeatable with `python3 -B fundamentals-replay/core_check.py > core.repeat.json`; compare to `core_check.json`.
