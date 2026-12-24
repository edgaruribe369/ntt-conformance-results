# What a restore report can certify

[Run the offline fixture](contract.py) with `python3 -B contract.py -v` using Python 3.11 or later. Seven tests use a synthetic manifest and invented timings. No keys, external services, production records or optional libraries are used. The example is independent of the local timing trials.

## A fixed historical decision

The manifest schedules 100 authorized attempts, grouped into four consecutive 250 ms windows by scheduled start. A terminal report arrives after every attempt has resolved. Require at least 95 validated restores within 100 ms of their scheduled start on the approved destination path. The deadline includes waiting and a separate application check. A check at exactly 100 ms counts as on time. A restore may finish in a later window.

The auditor compares each window and slot with the frozen manifest, then counts on-time, late and failed attempts. An explicit denial, timeout before job completion or failed application check stays in the denominator. An approved path is a precondition for the evidence. A record from a different path leaves the intended test unresolved.

| Evidence | Result |
|---|---|
| 95 timely validations and five late | PASS |
| 94 timely validations and six late or failed | FAIL |
| Missing, duplicated or shifted windows, even if the overall count is unchanged | INDETERMINATE |
| Unreconciled writer reset, schema change, merged attributes or repeated slot | INDETERMINATE |
| Unapproved path, pending check or inconsistent timestamps | INDETERMINATE |

Only PASS certifies this particular historical test. The auditor deliberately abstains on incomplete evidence. A different policy could derive partial bounds. The fixture trusts the manifest, producer identity, interval metadata, assignment of the destination and validation outcomes. It does not authenticate a log or establish what a real application executed. A historical pass gives no future service guarantee and cannot authorize key retirement.

## Two indistinguishable reports

In one pair of cohorts, all 100 jobs finish at 80 ms. Changing six application checks from successful to failed reverses the verdict without changing any job duration. In another pair, all checks succeed. Moving six checks from 100 ms to 101 ms reverses the verdict while every duration rounded down to a 10 ms bin stays identical. An exact reconstruction of either coarse report cannot recover the correct decision for both cohorts.

For one known target, compare any compressed design with a direct counter at the validated completion point plus the scheduled total and coverage evidence. Price window identities, deduplication, metadata, validation and storage too. Use synthetic identifiers confined to the test harness. Export coarse aggregate results only where permitted. Avoid payloads, keys, customer identifiers and persistent per-object labels. Aggregation alone provides no formal privacy guarantee.

## Two practical comparisons

1. **Restore testing.** [NIST SP 800-53A Rev. 5, CP-09(01) and CP-09(02)](https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.800-53Ar5.pdf#page=246) addresses backup reliability, integrity and sampled restoration of selected functions. [AWS Backup](https://docs.aws.amazon.com/aws-backup/latest/devguide/restore-testing.html) distinguishes job completion and optional validation. This fixture requires validation for its chosen decision. Its thresholds are illustrative. [AWS KMS](https://docs.aws.amazon.com/kms/latest/developerguide/rotate-keys.html) separately explains why ordinary key rotation leaves previously encrypted data unchanged.
2. **Metric semantics.** [RFC 2578 §7.1.6](https://www.rfc-editor.org/rfc/rfc2578.html#section-7.1.6) specifies Counter32 wrap. [RFC 2863 §3.1.5](https://www.rfc-editor.org/rfc/rfc2863.html#section-3.1.5) describes discarding interface-counter differences across discontinuities. [OpenTelemetry](https://opentelemetry.io/docs/specs/otel/metrics/data-model/#resets-and-gaps) tracks resets and gaps. Its [cardinality overflow](https://opentelemetry.io/docs/specs/otel/metrics/sdk/#cardinality-limits) can merge attribute sets, a separate issue from numeric wrap. [Prometheus](https://prometheus.io/docs/prometheus/latest/querying/functions/#resets) interprets decreases in ordinary floating-point counters as resets. Decode residues before exporting such counters. Follow [data minimization guidance](https://opentelemetry.io/docs/security/handling-sensitive-data/).

The separate `exact_delta` test assumes a continuous writer epoch, a nonnegative increment with a trusted upper bound and a wrapping counter. For modulus 256, readings 250 then 4 allow increments 10, 266 and so on. An upper bound of 265 singles out 10. At 266 two values fit. A reset invalidates the comparison. No amount of modular arithmetic recovers lost provenance.
