# Adaptive Checkpointing Under Write Budgets

Edgar Uribe · Consolidated working paper 10–11 · 23 December 2026 · Pending external review

[Paper](main.pdf) · [Source](main.tex) · [Two literature passes](PRIOR-REVISION.md) · [Independent implementation and proof review](AUDIT.md)

This is the preferred version of the checkpoint study. It integrates the probability, deadline and scaling results of [10](../10-replay-budgets/) and [11](../11-critical-checkpoints/). The old directories remain executable and supply the vector figures and baseline data. Clone the collection to build the paper.

## Three calculations

1. **Value of one extra attempt.** At 12 seconds per write and 133 per protected recovery with two interruptions, increasing the quota from 28 to 29 raises capacity by 17 useful seconds at a fixed 12,060-second deadline. Holding only the extra time fixed at 1,260 seconds instead gives a 260-second gain. Both figures are model outputs. [Section 9](dual.tex) includes the inverse recursion and complexity.
2. **Storage availability.** The binary row test checks recovery after erasures. An approved key, correct manifest and authenticated opening are additional requirements. The [layout analysis](layouts.tex) retains the last committed layout when a proposed write fails. With one interruption and a bound on restore-cost spread, the optimum comes from row minima of a rank-at-most-two real matrix. A counterexample shows the danger of omitting the bound.
3. **How much a change is worth.** The [observed timings](local.csv) cover 72 pairs of encrypted file round trips. The [180 comparisons](policies.csv) use separate scenarios, including an assumed extra cost per row. Choice of layout strictly helps in eight. At the median costs with three extra slots per row the best six-save schedule uses parity five times then copies once. The one-slot advantage over a fixed destination is too small to motivate a deployment without further evidence.

## Reproduce

Python 3.11+ with assertions. Run from this directory. The first two commands check the saved experiments offline using the standard library. The two queries take slack or total time, save duration, restart duration, interruption count and attempted-write quota.

```sh
python3 -B independent.py
python3 -B layouts.py --check
python3 -B independent.py --capacity 1260 12 133 2 29
python3 -B independent.py --deadline 12060 12 133 2 29
tectonic -X compile main.tex
```

In [layouts.py](layouts.py), `ready` takes a list of binary row masks, their arrival times, stripe dimension and tolerated further erasures. `run` returns worst-case extra slots indexed by initial layout. `envelope` returns the one-interruption capacity, destination indices and useful lengths. The independent checks enumerate rank losses, advance individual slots and bracket the closed capacity with the general solver.

For an optional new measurement with Python 3.12 and the installed PyCA package (original run used cryptography 50.0.2), run `python3 -B measure.py fresh.csv`. It creates a fresh file, uses ephemeral random inputs and keys, and removes the temporary images. Timings depend on host, caches, storage and concurrent activity. The stored data include elapsed nanoseconds for seal, split/encode, write/sync, read, reconstruction and authenticated open. The policy study rounds the median, nearest-rank p95 or sample maximum up to 100 microsecond slots, then adds 0, 2, 3, 5 or 10 modeled slots per stored row. The extra price of 3 was added to examine a crossover. A paired order and one skipped source block per trial do not emulate a storage cluster, a real key service or a crash. No source application data or key material are published.
