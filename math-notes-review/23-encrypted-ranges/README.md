# How Much Extra Data Must an Encrypted Range Read Fetch?

**Paper 23 · Edgar Uribe · 23 December 2026 · Working paper pending author and independent review**

[Paper, 12 pages](main.pdf) · [LaTeX](main.tex) · [Two prior-work searches](PRIOR-WORK.md) · [Planner](planner.py) · [Checks](verify.py) · [Measured reads](evidence/reads.csv)

A client requests a contiguous range of pages and authenticates every record needed for those pages. Which chunk boundaries minimize input bytes while keeping **every possible aligned range** within a specified allowance above its useful length?

For a 512 KiB object in 16 chunks, with 4 KiB pages, 16-byte tags and a 64 KiB limit on each plaintext chunk, the smallest possible allowance is **57,600 bytes**. Only equal chunks attain it. With an allowance of 73,872 bytes, the optimized boundaries saved 19.80% of input on new requests with the original demand pattern. Moving the popular regions made those same boundaries cost 14.74% more than equal chunks.

## Plan a layout

Use Python 3.11 or later. The planner and verifier use only the standard library.

```sh
python3 -B planner.py example.json
python3 -B verify.py
```

The [example](example.json) has ten cells and four chunks. Its exact optimizer returns lengths `[2, 2, 3, 3]`, cost 73,856 and worst excess 16,416. Run with the paper directory as the working directory. A JSON result with status `infeasible` exits 2. Malformed input raises a separate error. An absent or null budget removes the guarantee, leaving the chunk count and maximum length in force.

| Field | Meaning |
|---|---|
| `model.cells` | Number of equal-size atomic cells in the immutable object |
| `model.chunks` | Required number of chunks, all nonempty |
| `model.max_cells` | Maximum plaintext cells in a single chunk |
| `model.cell_bytes` | Positive bytes per cell |
| `model.extra` | Positive fixed charge per accessed chunk, including its tag |
| `requests` | Arrays of two zero-based cell offsets, start inclusive and end exclusive. Repeats count. |
| `budget` | Optional nonnegative integer maximum excess over useful bytes for any aligned nonempty range |

The planner uses separate start and end histograms to compute total charge, then enumerates at most `chunks × max_cells` vectors of upper limits. The tool is designed for moderate planning grids. Choose a meaningful alignment unit before applying it to large objects. Do not put sensitive access traces in the repository. Aggregated endpoint counts can still disclose which regions are popular.

## Rerun the encrypted file exercise

Use a POSIX machine with `os.pread` and PyCA `cryptography` installed. [Versions](evidence/versions.json) records the tested environment. Select a new directory for results.

```sh
tmp=$(mktemp -d)
python3 -B lab.py "$tmp/run"
python3 -B verify.py "$tmp/run"
cmp evidence/reads.csv "$tmp/run/reads.csv"
```

Each of seven local temporary files receives new random data, a fresh AES-256-GCM key and one authenticated encryption per chunk with its unique index as nonce. The expected immutable object ID, complete layout, position and length information are authenticated. A range returns only after every contributing chunk opens successfully. The test compares each output with the source bytes. Neither keys nor file contents are saved in the evidence. This experiment provides no production key lifecycle, persistent manifest distribution or rollback policy.

The offline verifier checks the recorded evidence and math. Only `lab.py` repeats encryption and file reads.

| What the local file exercise measured | Count |
|---|---:|
| Range reads matching original bytes | 82,992 |
| Successful authenticated record opens | 420,324 |
| Bytes delivered by file reads | 13,299,138,112 |
| Useful bytes returned | 10,661,625,856 |

These inputs are synthetic. File read sizes do not measure physical storage traffic, elapsed time, or cloud cost. The seven runs include two identical layouts exercised on different fresh files. Reading a selected range does not test the rest of an archive.

## Review the claims

- [study.py](study.py) defines training, repeat and shifted workloads and regenerates [layout costs](layouts.csv). It includes equal layouts at 8, 16 and 32 chunks. The equal 32-chunk layout used fewer bytes than the tuned 16-chunk layouts at the price of more tags and more opens.
- [verify.py](verify.py) independently compares a second dynamic program with the boundary optimizer, checks every saved read aggregate by assigning cells to chunks and tests the theorems against small exhaustive searches. Run without Python optimization flags.
- [sensitivity.py](sensitivity.py) repeats byte accounting on 64 further simulated workloads with layouts held fixed. Its [192 comparisons](sensitivity.csv) are separate from the measured local file runs. The same-demand advantage and shifted-demand loss persisted in all 32 trials in each group.
- Use `tectonic main.tex` to rebuild the manuscript. The compiled copy is [main.pdf](main.pdf).
