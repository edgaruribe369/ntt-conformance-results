# When One Tool Check Supports Both Answers

Edgar Uribe · 22 December 2026 · Working paper

A verifier scores a fixed list of answers by adding up the weights of their successful checklists. If every vote for one answer implies a corresponding vote for another, the verifier may be able to stop before asking for those facts. This study gives a sufficient stopping test, an exact structural characterization, and an offline document-routing exercise. The application is a small learned router. We did not run a production LLM or measure a speedup in seconds.

[Full proof source](paper/main.tex) · [Implementation](checklists.py) · [Guard and support tests](verification-results.json) · [Routing results](routing-results.json)

## Main results

- Sections 4 and 5 characterize when inclusion matching is exact for all weights and what survives arbitrary later observations.
- Section 6 characterizes the sets of calls one can condition on to guarantee exactness for every weighting after all subsequent observations.
- Section 7 gives a growing separation from optimistic score intervals even after equal terms are cancelled. A specialized logical rewrite can also solve this structured example.
- Section 10 compares increasingly strong stopping tests on the same call order. With 12 terms and up to three terms per trace, simple interval stopping used 547 calls, cancellation 531, implication matching 529, and literal enumeration 529, versus 612 calls for full verification. All decisions matched the full router. It assigned 39 of 51 sections to their true source.

## Reproduce

From this folder run the following commands on a POSIX system with Python 3.12. Both scripts use only the standard library and make no network calls.

```sh
python3 -B verification.py | cmp - verification-results.json
python3 -B routing.py | cmp - routing-results.json
```

The routing exercise includes 12 additional deterministic call orderings. Exhaustive comparison takes longer than calling the matching test alone. Each program prints its full JSON result. To inspect results directly, omit the pipe and comparison.

The optional source check accepts the [public-disclosure folder from the exact source revision](https://github.com/edgaruribe369/ntt-conformance-results/tree/10f12a2fc989ddd41652ab7d933b1d5b9c76063e/public-disclosure) as an argument.

```sh
python3 -B routing.py /path/to/public-disclosure | cmp - routing-results.json
```

The script checks each section's extracted word facts and source checksums against the bundled fixture before computing the scores from the full text. The fixture retains just the union of selected words across folds. Re-ranking on that subset reproduces the same per-fold vocabulary because all top words for each fold were retained. The fold-specific selection and weights use training sections only.

## Integration contract

Inputs are nonnegative integer weights. For each answer, a dictionary maps the bitmask of a trace's requirements to its weight. Use one distinct bit for each immutable Boolean tool result. Mask zero represents an already-earned vote. Ties favor the earliest answer. No call is debited twice in a single decision.

```python
from checklists import run

# One vote for a verified source. The second answer also needs a recent date.
roster = [{1: 1}, {1 | 2: 1}]
def should_be_unnecessary(bit):
    raise AssertionError("a redundant call was made")
assert run(roster, should_be_unnecessary, [1, 2], method="flow") == (0, 0)
```

The exact branch and literal methods are intended for small audits. General workflow dependencies, mutable documents, hidden restrictions on the possible fact patterns, and bulk pricing require separate modeling.

## Rights

The [MIT license](LICENSE) applies to the original Python code. The manuscript and its source are separate works by Edgar Uribe. The fixture is an extraction from the author's three public working papers linked above. Cite the specific paper and section when interpreting the reported results.
