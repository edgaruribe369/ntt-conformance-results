# Exact Decisions from Partially Read Attention Blocks

Edgar Uribe · 23 December 2026 · Working paper pending review

[20-page PDF](main.pdf) · [LaTeX](main.tex) · [Literature and scope](../PRIOR-WORK-5.md) · [Collection](../README.md)

For one query, all unread keys in a page have costs in a common interval and their total cost is known. With one-hot labels, the lower mass of a proposed winner and the upper mass of each individual rival can be attained together. That gives an exact strict-winner test for these summaries in real arithmetic. The implementation rounds outwards. A true tie or too little precision can require more work.

**Decision at stake.** A page index can cost more bytes than the entire scan it replaces. In the digits illustration, the pair reader saves 75.36% of modeled bytes in one configuration. A four-key layout skips 94.91% of payload under the fixed rule yet adds 10.05% to the cold bill. The paper separates agreement with the full classifier, label accuracy, memory traffic and deadlines.

## Reproduction

Run in this folder using Python 3.11 or later with assertions enabled. The standard library suffices. Checking does not download anything.

```sh
python3 -B audit.py
python3 -B study.py --check
python3 -B digits.py --check -v
python3 -B routing.py --check -v
python3 -B batch.py --check
python3 -B figures.py --check
```

The 27 tests include independent finite enumeration, checks of rounded exponential intervals, weighted routing comparisons, and sample-without-replacement moments. The offline commands check recomputation from the included derived data. For a full rebuild use the pinned input and attribution in [DIGITS.md](DIGITS.md).

```sh
python3 -B digits.py --source /path/to/digits.csv.gz --check
python3 -B routing.py --source /path/to/digits.csv.gz --check
python3 -B batch.py --source /path/to/digits.csv.gz --check
```

The source checks validate the decompressed bytes and rebuild query outcomes, including the full decision, individual page enclosures and every requested-page set in the batch calculation. To regenerate the derived data, omit `--check` and run in the order above, then run `python3 -B study.py` and `python3 -B figures.py`. To typeset the manuscript, run `tectonic main.tex`. PDF hashes may change with local build settings.

## Reading the evidence

| Files | What is checked |
|---|---|
| [certify.py](certify.py), [audit.py](audit.py) | Integer exponential enclosures, sharp one-hot bounds and strict winners |
| [scalar.py](scalar.py), [study.py](study.py) | Exact rational normalized outputs, finite stopping bound and mass comparisons |
| [scalar.csv](scalar.csv), [mass.csv](mass.csv) | 336 controlled signed designs and 95 denominator comparisons |
| [digits-summary.csv](digits-summary.csv), [DIGITS.md](DIGITS.md) | 180 summaries from 17,820 query settings, with three reading policies each |
| [routing.csv](routing.csv), [ROUTING.md](ROUTING.md) | 3,564 paired routing settings and 36 summaries on label-pure pages |
| [batch.py](batch.py), [masks.csv](masks.csv), [batch.csv](batch.csv) | 2,376 query/temperature/capacity records and 566 batch scenarios |

For example, to compute the sharp range of a signed output from a single page, run the following in Python.

```python
from scalar import interval
from fractions import Fraction

# (values, lower distance, upper distance, distance sum)
low, high, steps = interval([((-1, 1), 0, 2, 2)], base=2)
assert (low, high) == (Fraction(-3, 5), Fraction(3, 5))
```

The signed solver uses rational values, a nonnegative integer cost range and an integer base of at least two. The digits path separately encloses exponential weights for integer temperature. No step relies on the host floating-point exponential to decide the digits label.

## Shared batches

Each row of [masks.csv](masks.csv) records the page set as a hexadecimal bit mask for each reader. Bit zero denotes page zero. The global reader corresponds to the summed-width order in the main experiment. The batch model samples distinct queries uniformly from the 297 records, keeps their individual requests fixed, fetches the index once and fetches each requested page at most once. The full scan has the same sharing privilege. The `first_loss` column is the first batch size with expected cost at least 97,500 bytes. The last two columns give exact fractions for payload mean and variance. Logical bytes do not include compute time, table access, construction cost or index updates.

ChatGPT assisted with research, writing and implementation. These are retrieval experiments on public handwritten digits and constructed scalar problems. They do not establish language-model quality or hardware speedups.
