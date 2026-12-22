# What migration dashboards and release reports can miss

**Edgar Uribe** · [Author profile](https://github.com/edgaruribe369) · 22 December 2026

Two decisions depend on information that a summary can discard. A migration team wants to know which connections used hybrid key exchange. A release team wants to know whether every required case produced acceptable results. The tests below show how a dashboard can give the same answer for two different histories.

## White papers

- [When the percentage is right and the connection is wrong](TLS-Connection-Evidence.pdf) · TLS, proxies, request coverage and client compatibility.
- [What four passing tests leave out](Test-Report-Evidence.pdf) · How missing information changes release decisions.
- [Short engineering bulletin](BULLETIN.md) · [Cite the papers](research.bib)

## A rollout decision that changes at 93%

The same 99% hybrid connection rate on each side of an HTTPS proxy can hide different outcomes. In a controlled comparison, both hops carried 950 of 1,000 requests over hybrid connections. When the 50 exceptions overlapped, 950 requests met a two-hop rule. When they affected different requests, only 900 did. A 93% target separates the workloads. This target is illustrative.

| Local study | What to look for |
| --- | --- |
| [Pooled HTTPS](pool-study/) | Reproduce all four workloads with 4,000 requests. |
| [HTTP/2 cutover](h2-study/) | A single new hybrid handshake can coexist with 10% or 90% hybrid request traffic. |
| [Client compatibility](eligibility-study/) | Success-only coverage rose to 100% with no extra hybrid completions. |
| [Fresh HTTPS proxy](hops-study/) | Check each network hop against the intended rule. |
| [Session resumption](tls-study/) | Compare actual current groups with the earlier session labels. |
| [Dashboard audit](rollup-study/) | Keep overcounts, undercounts and missing observations separate. |
| [Bounds calculator](bounds-study/) | Evaluate an all-hop requirement when only matched group totals are available. |
| [Test-report audit](retry-study/) | Exhibit identical summaries with different release decisions. |

Run `python3 -B verify.py` from this folder to check the included tables, synthetic examples and offline controls. The full resumption rerun requires a separate local build. Follow each study's instructions for fresh live measurements. The repository does not schedule any hosted jobs.

## 1. Record the current TLS exchange

**A resumed connection can use a different group.** In each of two runs, 64 resumed connections went from classical to hybrid and 64 went from hybrid to classical. All 512 connections per run used the same TLS 1.3 cipher suite. The current server key share and both endpoint reports agreed in every case.

A worked example shows why this matters. Imagine a team marks the first connection as hybrid and copies that label to the resumed connection. For each of the 64 hybrid-to-classical pairs it would report a hybrid exchange where the current connection used X25519. The reverse transitions would hide 64 hybrid exchanges. **The aggregate hybrid percentage would still look exactly right.** A correct fleet total can conceal incorrect per-connection labels.

| Resumed connections per run | Actual classical | Actual hybrid | Total |
| --- | ---: | ---: | ---: |
| Previous label was classical | 64 | 64 | 128 |
| Previous label was hybrid | 64 | 64 | 128 |
| Total | 128 | 128 | 256 |

The equal frequencies were chosen to make the contrast clear. No production error rate follows. Keep a current group, the evidence source, the network hop and the resumption status together. When the current exchange is unresolved, mark it unknown. A hybrid exchange alone says nothing about whether authentication used a post-quantum signature.

[Run the loopback study](tls-study/) · [Results](tls-study/summary.txt)

## 2. Preserve the path to a passing test

A Python test job finishes with four passes in two scenarios. One scenario needed a fifth attempt. A second experiment groups histories that would look identical after retaining only the final result for each test. Across 24 separately labeled examples, even an optimal deterministic decision using that view alone must get at least six approval decisions wrong. The complete event checker matched all 24.

Keep the run, shard, case, attempt and outcome until the decision is made. Show recovered tests separately. Require an explicit policy for allowed skips. Only a trusted producer and an independently established plan can give this evidence meaning.

[Run the study](retry-study/) · [Try the four-test demo](retry-study/unittest-demo/) · [Compare 32 field subsets](retry-study/results.csv)

## Scope and related work

The TLS study used one local Linux host, two Go versions and Node.js with OpenSSL. The test-report study used constructed data and controlled inputs. These are preliminary functional findings. They demonstrate no cryptographic break or defect in any named product.

[Delgado (2026)](https://arxiv.org/abs/2605.02978) distinguishes several forms of TLS evidence. [Bazel](https://github.com/bazelbuild/bazel/blob/master/src/main/java/com/google/devtools/build/lib/buildeventstream/proto/build_event_stream.proto) already represents retry attempts and shards. The [earlier NTT timing study](../../README.md) separates test-driver time from verification time. [Related implementation benchmarks](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000003-fast-mlkem-mldsa) measure the cryptographic routines themselves. Those timings cannot be compared directly with the test-driver results.

## Cite these results

Edgar Uribe. *What migration dashboards and release reports can miss*. Research note, 22 December 2026. [Permanent project path](https://github.com/edgaruribe369/ntt-conformance-results/tree/main/studies/2026-12-22).

The [MIT license](LICENSE) covers original test code in this directory. The research notes, measurements and result tables remain separate from the code license.
