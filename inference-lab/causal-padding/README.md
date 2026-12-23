# The Price of Causal Padding

Edgar Uribe · 22 December 2026 · [Working paper](Causal-Padding.pdf) · [Proofs](paper/main.tex)

Exactly one response on a fixed schedule carries extra data. If one possible increment is at least as large as all others combined, the paper solves the minimum worst-input expected byte cost for a sender that learns one response at a time. The privacy constraint limits the total variation distance of every input's length distribution from one common simulator.

**Ordering result.** If the dominant position is fixed, put the smallest permitted increments before it in increasing order. The rest can follow it in any order under these assumptions. Reordering must respect dependencies in the actual application.

## Reproduce

Use the [parent requirements](../requirements.txt). Both programs run locally with generated data.

```sh
python3 -B padding.py > local-padding.json
python3 -B swap.py > local-order.json
```

- [padding.py](padding.py) checks 156 rational constructions, 468 numerical optimization comparisons and 3,715 authenticated frame round trips. See [results.json](results.json).
- [swap.py](swap.py) checks 282 curve comparisons, the ordering corollaries and another 312 numerical programs. See [swap-results.json](swap-results.json).

The AES-GCM demonstration tests recovery and serialized lengths. The proof concerns length distributions only. It assumes one active slot, known increments, fixed release times, and a public order chosen before any requests. A variation allowance of 0.5 is permissive. On the three-slot example at 0.1 the order made no difference.

MIT covers [the original code](LICENSE). The paper and its source are separate works.
