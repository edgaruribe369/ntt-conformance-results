# PQ migration audit

[Project index](../) · [Citation](CITATION.cff) · [TLS white paper](../studies/2026-12-22/TLS-Connection-Evidence.pdf) · [Laboratory studies](../studies/2026-12-22/)

Edgar Uribe · v0.1.0 · [MIT](LICENSE) · Python 3.10+ · Offline pilot

**How many requests used an approved hybrid key exchange on every required TLS hop?** Two pools can each show 99 hybrid connections out of 100 while serving very different amounts of traffic. This command starts with the requests that should have been observed. It matches each request across hops and reports the lowest and highest coverage consistent with the supplied observations.

## Try it in one minute

Run from this folder. No dependencies, privileged access, active scans or credentials are required. Optional installation with `python3 -m pip install .` exposes the `pqaudit` command. The source checkout includes examples, tests and the standalone AWS adapter.

~~~sh
python3 -B -m pqaudit --roster examples/roster.csv \
  --observations examples/observations.csv --hops edge,origin \
  --target 93 --out first-report
~~~

Open `first-report/report.html` locally or read `first-report/report.json`. Use a fresh output directory for each run. The synthetic cohort has 40 requests. At least 38 and at most 39 meet the policy. A target of 93% requires 38, so the result is **MEETS**. Add `--max-moved 2` and change the output directory. The interval becomes 37–39 and the result is **UNRESOLVED**. This is a sensitivity analysis. The tool never estimates the number of bad joins.

| Status | Exit | Suggested action |
| --- | ---: | --- |
| MEETS | 0 | Confirm population and source assumptions before proceeding. |
| BELOW | 1 | Even the optimistic count misses the threshold. Review the failing hop and traffic mix. |
| Invalid run | 2 | Correct the input, parameters or output path. Discard partial files. |
| UNRESOLVED | 3 | Check unknown or unmatched records. Improve provenance or linkage before deciding. |

The JSON object is printed to stdout. A pipeline should proceed only on exit 0. Thresholds are rounded up to the next whole required request using exact decimal arithmetic.

## Bring your data

Use private working directories and short, opaque request IDs. Never supply key material or message contents. Report files include counts and the operator's hop aliases. Choose aliases that are safe to display.

1. Establish a complete roster from an independent source. Each request must cross each required hop exactly once. Partition cache hits, retries, fan-out and bypass paths into populations with their own policy before importing. Omitted requests cannot be inferred.
2. Export UTF-8 CSV with exact headers as in [roster.csv](examples/roster.csv) and [observations.csv](examples/observations.csv). Each ID appears once in the roster. Attach the actual connection to each request, including requests on pooled connections. Duplicates and observations outside the named population are errors. Row order is immaterial.
3. Specify comma-separated hop names, an operator-chosen percent target, and a defensible upper bound on possibly reassigned rows. The default assumes correct linkage. Positive movement budgets require exactly two hops. If there is no tighter limit under the permutation model, set the budget to the roster size.
4. Keep source labels conservative. They are assertions from your collector. The command cannot independently authenticate them.

| Observation source | Interpretation |
| --- | --- |
| `current` | Collector verifies the group used for the serving connection's own exchange. That connection may serve many requests. |
| `reported` | A telemetry label of uncertain provenance. Counted as unknown unless `--trust-reported` is set for a distinct analysis of reported labels. |
| `unknown` | Insufficient information. Missing observations are also unknown. |
| `no-share` | Confirmed absence of a fresh exchange on the serving connection. Does not qualify under this policy. |

The allowlist follows [RFC 10024 section 7](https://www.rfc-editor.org/rfc/rfc10024.html#section-7). It accepts SecP256r1MLKEM768, X25519MLKEM768 and SecP384r1MLKEM1024, or decimal 4587, 4588 and 4589. Names are case-insensitive. The listed classical groups in [core.py](pqaudit/core.py) and explicit NONE do not qualify. Unrecognized names and codes stay unknown. A classical exchange can still provide encrypted transport.

**Scope.** This measures an operator-defined key exchange policy for the supplied cohort. It says nothing about certificate algorithms, application encryption, forward security of resumed sessions, fleet-wide readiness, cryptographic strength or compliance. Missing is a subset of unknown. The output contains bounds, not statistical confidence levels. Review the [model and its assumptions](LINKAGE.md), especially when observations share connections or may be correlated. The core retains the roster in memory.

## AWS and validation

The [ALB importer](alb/README.md) reads local access and connection logs, including gzip files. It covers the incoming hop only and marks its labels as reported. Test it first on synthetic data.

~~~sh
python3 -B alb/test_alb.py --demo demo
python3 -B alb/alb_import.py --access demo/access.log --connections demo/connections.log.gz --out imported
python3 -B -m pqaudit --roster imported/roster.csv --observations imported/observations.csv --hops edge --target 93
~~~

The last command deliberately exits 3. Access log delivery is best effort. Reconcile completeness separately. Do not reuse generated IDs across imports.

~~~sh
python3 -B -m unittest discover -s tests -v
python3 -B alb/test_alb.py -v
~~~

The [independent SQLite recount](replay/README.md) and the end-to-end replay use the [original local TLS trials](../studies/2026-12-22/pool-study). The replay skips when the sibling data is absent unless `PQAUDIT_POOL_CSV` points at a local copy of `observed.csv`. At 93%, the aligned schedule qualifies 950 of 1,000 while the separated schedule qualifies 900. Both have 950 qualifying requests on each hop. With uncertain linkage, the decisions first become unresolved at 42 and 60 possibly reassigned rows, respectively. Those are conditional thresholds for these workloads. The AWS adapter has been tested with synthetic logs only.
