# When separate counts can settle a decision

Edgar Uribe

Two archived proxy workloads each have **950 of 1,000 hybrid requests on each hop**. A target of at least 930 requests with both hops hybrid passes in one workload and fails in the other. The same counting question arises when two test shards must agree on a release, or when an update must keep every previously passing text above a threshold.

## Reproduce

Use Python 3.10+ from this directory in the full repository. The script reads the three [archived study tables](../../studies/2026-12-22/) and [paired model counts](../paired/profiles.json). It checks file digests before computing the [report](summary.json). No connections, model inference or test jobs are run.

```sh
python3 -B joined.py > local-summary.json
cmp summary.json local-summary.json
python3 -B -m unittest discover -v
```

If the studies are stored separately, supply `--studies /path/to/studies/2026-12-22`. The model profiles stay in the adjacent `paired` directory.

## One calculation, three different questions

Given one common roster of $n$ observations, two labels apply to $a$ and $b$ observations respectively. Their overlap $J$ satisfies

$$
\max(0,a+b-n)\le J\le\min(a,b).
$$

The upper endpoint nests the smaller set in the larger. The lower endpoint separates the sets as far as possible. With only the two counts per known stratum, sum those endpoints across strata. These are feasible ranges for binary tables given the retained counts. Additional constraints on real records may narrow them. A minimum target is met if the lower bound meets it, missed if the upper bound falls short, and otherwise unresolved. A maximum target reverses those tests.

| Observations | First label count | Second label count | Possible overlap | Observed overlap |
| --- | ---: | ---: | ---: | ---: |
| Light TLS, 1,000 requests | 999 | 999 | 998–999 | 999 |
| Aligned TLS, 1,000 | 950 | 950 | 900–950 | 950 |
| Separated TLS, 1,000 | 950 | 950 | 900–950 | 900 |
| Split TLS, 1,000 | 500 | 500 | 0–500 | 0 |
| Fresh TLS, 32 | 16 | 16 | 0–16 | 8 |
| Test reports, 24, retries allowed | 16 | 14 | 6–14 | 8 |
| Same reports, clean only | 12 | 11 | 0–11 | 3 |
| Small model pairs, 1,728 text blocks | 1,497 | 129 | 3–129 | 41 |
| Qwen4 pairs, 260 text blocks | 78 | 176 | 2–26 | 11 |

**TLS.** The labels are hybrid group observations on the front and back connections for the same request. The 930 target applies only to the four pooled workloads. For light and split it is decidable from request counts alone. All four schedules used 99 hybrid connections per 100 on each hop. Connection counts have a different denominator.

**Retries.** Each label means that the respective shard meets the [written policy](../../studies/2026-12-22/retry-study/holdout/README.md). The script checks attempt sequences within the planned shard, preserving duplicates. Both shards clean gives CLEAN. Any blocked shard gives BLOCK. The remaining cases give RECOVERED. Joined labels matched all 24 fixture labels, with 3 clean, 5 recovered and 16 blocked. A joint table counts the approvals. Individual verdicts still require the report association.

Thirteen reports show exactly four final passes, including **8 blocked**, 3 recovered and 2 clean. Four show three passes and the permitted gamma skip, including 1 blocked, 2 recovered and 1 clean. A deterministic decision from final outcomes alone makes at least $5+1=6$ binary errors on these fixtures. The projection takes the highest attempt per case and breaks equal-attempt ties by greatest outcome string. Retaining separate shard approval counts **within** each final view narrows the possible approvals to 6–11. Grouping instead by the multiset of shard and outcome pairs gives 7–8. Both stratifications assume reports can already be assigned to common groups.

**Models.** The first label is ordinary bf16 passing a 99% per-text agreement target. The second is column-wise bf16 failing it. The intersection counts newly failing texts. The bounds preserve base, adapter and length. With a cap of zero new failures per pair, 13 of 18 small comparisons were unresolved from separate counts. Pairing gave 10 holds and 3 passes among those 13. For Qwen4 the three unresolved comparisons gave two holds and one pass. See [paired analysis](../paired/) for source alignment limits. Agreement measures correspondence to a reference, independently of task quality.

## How much does order matter?

As an exploratory check, assign each pooled request with zero-based ordinal $i$ to $\lfloor(i+p)/w\rfloor$. For each width $w$, test every phase $p=0,\ldots,w-1$. Each hop retains separate counts in exactly the same buckets. The end buckets may be short.

At width 41, **all 41 phases** settle all four 930-request decisions. The aligned schedule has one boundary between the 950 jointly hybrid requests and the last 50. Only a bucket spanning this boundary can lower the guarantee, by at most $\lfloor w/2\rfloor$ requests. With 20 requests of slack, width 41 suffices. At width 42, one phase lowers the bound to 929. At width 50, nine phases are unresolved.

The effect depends on the schedule. As a sensitivity check, take the original request pairs in order $37i\bmod 1000$ before grouping. Since 37 and 1,000 are coprime, every pair occurs exactly once. **Zero of 41 phases** now settle either aligned or separated. The original joint counts remain 950 and 900. This is a regrouping of recorded rows. It does not establish a universal bucket size or a way to match unrelated logs.

## Sources and limits

The original [pooled HTTPS](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/pool-study/observed.csv), [fresh HTTPS](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/hops-study/observed.json) and [synthetic retry reports](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/retry-study/holdout/cases.json) are controlled fixtures. This secondary analysis estimates no production rate. Bounds assume complete matched rosters. They cannot authenticate observations, diagnose missing records or identify affected requests. The original pooled study already reported its marginal bounds. The grouped comparisons and phase sweep are retrospective.

Original code and documentation © 2026 Edgar Uribe, [MIT](LICENSE). The model summary adapts [Fair Merge](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e) measurements © 2026 Edgar Uribe, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), into overlap counts and per-pair decisions.
