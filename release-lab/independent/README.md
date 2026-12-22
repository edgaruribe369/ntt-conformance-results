# Streaming reference and clustered workload

Edgar Uribe

The generator creates a deterministic stress workload of paired, arbitrary unsigned labels. The reference reads the compact roster into memory and compares each pair of prediction streams in chunks of at most 16,384 positions. Both use Python 3.10+ and the standard library. No model or text corpus is involved.

## Reproduce locally

Run these commands from this directory. Choose a new output directory each time. The generator refuses to overwrite an existing directory.

```sh
python3 -B generate.py workload
python3 -B reference.py workload
python3 -B -m unittest -v test_reference
```

Use `--blocks 1` on the generator for a small development case. The default is 64 blocks. Keep the generated binary files and roster local. [expected.json](expected.json) contains the default aggregate result.

## Contract and scope

The trusted `roster.json` object contains `evaluation_id`, `tokenizer_id` and `examples`. Each example is a two-element array with a strictly increasing string identifier and a positive integer count. Positions start at zero within each example. The two flat files `reference.u32` and `candidate.u32` have one little-endian unsigned 32-bit token identifier per position in roster order. The reference rejects malformed rosters, short files and trailing bytes.

The caller must establish that the roster, tokenizer and both streams correspond to the same ordered positions. A count check cannot establish that correspondence. The calculator compares token IDs, with no vocabulary mapping or normalization.

For $n$ positions and $m$ disagreements, the displayed agreement is $\lfloor10^6(n-m)/n\rfloor$ ppm. The decision compares $10^6(n-m)$ directly with $n$ times the target ppm. The global decision uses all positions. The example counts and worst agreement are separate diagnostics.

## Fixed workload

Each block has 129 examples and 131,072 positions. Nine examples receive one contiguous burst each. The burst lengths sum to 1,024 positions. The longest example has 65,549 positions and 512 differences, meeting 99%. Eight shorter affected examples fall below that threshold. All other examples match.

| Default workload | Value |
|---|---:|
| Positions | 8,388,608 |
| Bytes per binary stream | 33,554,432 |
| Examples | 8,256 |
| Matching positions | 8,323,072 |
| Required matches at 990,000 ppm | 8,304,722 |
| Mismatches | 65,536 |
| Examples with mismatches | 576 |
| Examples below target | 512 |
| Worst example agreement | 0 ppm |
| Global agreement, rounded down | 992,187 ppm |

The global test passes while 512 examples fall below the target. This difference is built into the fixture. It demonstrates how aggregation affects a release decision and supplies no evidence of language-model performance.
