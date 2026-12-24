# Supplemental experiment for rank-based conformance evidence

Edgar Uribe · December 24, 2026

## Scope and provenance

This experiment compiles the unmodified scalar multiplication and reduction
extraction from OpenSSL 3.5.10, pinned to commit
[938b2b47eb2a7c2d12fd0f23aa14b560249883ca](https://github.com/openssl/openssl/blob/938b2b47eb2a7c2d12fd0f23aa14b560249883ca/crypto/ml_kem/ml_kem.c).
It uses public normalized synthetic field inputs and compares every recorded
coordinate to the independent quadratic-convolution reference in [Two Probes,
With a Proof](https://github.com/edgaruribe369/ntt-conformance-results/tree/40e54de4f4131355685571f329fe841db3f910ef/mlkem-support-probes).
The reference follows [Algorithms 11–12 of FIPS 203](https://doi.org/10.6028/NIST.FIPS.203).
The source fixture copies only the files required for execution. Every copied
file is checked against the prior project's immutable manifest. The source
extraction retains its upstream notices, Apache-2.0 terms and exact line-range
metadata in `source-fixture/upstream`. Original experimental code is MIT.

The standalone wrapper with [0,3328] inputs and disjoint operands inherits the
two-monomial source-level support proof of the prior preprint. Each of its
256 output lanes has two independent coefficient directions in the residual
model. The analysis uses the same support model for every comparison.
Scoped receipts bind an input, verified output lanes, referenced result,
experiment/model identity and compiled artifact digest. The experiment trusts
its own local measurement process. These hashes bind locally trusted records.
They provide no authentication of an external signer, runner, or measurement.

Three local GCC profiles use -O0, -O2, and -O2 with undefined-behavior
sanitizer. This experiment concerns the extracted kernel on one x86-64
machine. Its task profiles and event graph are modeled. It makes no claim of
whole-library conformance, security, production timing, source-to-binary
equivalence, multi-host replication, or cross-artifact evidence reuse.

## Planning comparison

A probe takes two complete 256-entry vectors. A full response contains
256 output entries. Each constituent audit asks about a specified linear
functional at every lane of one parity, so four constituent audits jointly
ask for both coefficients at all lanes. The full rank check is per output
lane. It uses the two public monomial products as the columns for a row
and the confirmed target linear forms as the rows to be spanned. Because
coefficient vectors from distinct lanes vary independently in the stated
model, evidence never transfers between them. The approved input portfolio
is finite and fixed in advance.

| Modeled portfolio | Independent minimum tasks | Exact input dedup | Best union among all taskwise minima | Greedy rank deficit | Joint exact | Max lane deficit |
|---|---:|---:|---:|---:|---:|---:|
| Cold, mixed inputs allowed | 4 | 4 | 4 | 2 | 2 | 2 |
| Full calibration receipt, mixed inputs allowed | 4 | 2 | 1 | 1 | 1 | 1 |
| Full calibration receipt, isolated inputs only | 4 | 2 | 2 | 2 | 2 | 1 |
| Even-lane calibration receipt, mixed inputs allowed | 4 | 3 | 3 | 2 | 2 | 2 |
| Limited block catalogue, single task | 2 | 2 | 2 | 3 | 2 | 1 |

Counts refer to fresh calls once the named existing receipts are admitted.
For each alternative, the harness separately executed its complete planned
schedule. Each experimental mode first verified candidate inputs and the
calibration receipts. These initial catalogue validations are reported
separately and are not credited as savings. The comparison assumes unit
incremental evaluation costs with support, artifact and reference audits
already complete. No latency was benchmarked.

For the cold portfolio, each separate task can finish in one call only by
isolating its own monomial. A dense row alone cannot establish a single
coefficient because the other coefficient is also unknown. All four isolated
inputs differ, so exact deduplication and optimal tie coordination both retain
four. Two mixed rows jointly span the same two directions across every lane.
In the warm full calibration case, those coordinated minima can select a
common mixed vector, so the stronger baseline ties the joint plan. If only
the isolated inputs are approved, the same existing full calibration leaves
one dimension per lane, yet no isolated input adds an equation on both
parities. In the even-only case, the existing vector confers no odd-lane
information. The joint plan chooses one odd isolate plus a mixed vector.
Independent odd coefficient tasks each choose their distinct isolate and an
even coefficient task requires another input.

The limited catalogue deliberately contains a probe that covers 96 of 128
required blocks, distributed across two halves, plus one probe for each
64-block half. Greedy immediate rank-deficit reduction chooses the 96-block
probe and still needs both half probes. The optimum consists of just those
two halves. This comparison demonstrates restricted-palette behavior on
the compiled fixture, with a contrived portfolio and no industry frequency
claim.

## Gate scope controls

The modeled prerequisite poset has build first, arithmetic and
interoperability independently afterward, and release last. Targets are
pending until any listed exit event occurs. The full calibration receipt
supplies one row per lane. The two singleton exit groups collectively span
the mixed multi-exit target. The compiled singleton representation preserves
the exact evidence spans at all **six** legal ideals of the prerequisite
poset. In the contrasting configuration the singleton groups comprise even
lanes only. The mixed multi-exit target remains independent on **128 odd
lanes** after calibration, and a gate that needs it fails the span
comparison. This is a modeled obligation counterexample using actual
fixture feature rows, rather than an observed software defect.

## Observed runs

Per compiler profile, the harness checked **128 standardized roots**, ran
**11 catalogue and calibration vectors** with **2,688 scoped comparisons**,
and replayed the alternative trial schedules for **62 fresh full-vector
calls** and **15,872 comparisons**. Across the three profiles the experiment
ran **219 calls and 55,680 coordinate comparisons**, all in agreement.
Counts include repeated evaluation across alternative plans. Seven binding
controls per build passed. The same observed results across builds did not
allow receipt reuse across them. The cross-build control rejected all **66**
receipt transfers (11 records times six ordered distinct profile pairs).

The prior fixture's independent original reproducibility script also
reproduced its full output byte-for-byte on the same machine. The original
suite is kept distinct from the fresh experimental counts above.

## Reproduce

From this directory, run `python3 -B replay.py`. It rebuilds three profiles,
verifies pinned source and model identities, and compares all plans, output
digests, scopes, compiler flags, counts and binding controls with `results.json`.
It checks each receipt's binding to its local build, then ignores host and
compiler descriptions and the necessarily build-specific binary digests.
Use `python3 -B replay.py --cc gcc` to select a GCC-compatible compiler with
undefined-behavior sanitizer support. The C wrapper checks the supported
integer widths and promotions. The recorded measurements use GCC on x86-64.

Run `python3 -B study.py > replay.json` to retain the complete report. On the
same toolchain and architecture, `cmp replay.json results.json` compares the
binary identities too. From `source-fixture/`, run `sh reproduce.sh`
independently to replay the original fixture. These scripts access no network
and need no third-party Python packages.
