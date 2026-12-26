# Which Revocation Updates Should Survive?

**Edgar Uribe · December 25, 2026 · Research preprint**

[Read the paper](paper/CRL-Fanout.pdf) · [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [Cite](CRL-Fanout.bib) · [Data provenance](PROVENANCE.md)

A managed certificate issuer can offer a current complete revocation list and signed updates for different cache ages. Which updates should it publish if a group of clients loses its cache and one update becomes unavailable?

The study solves that single-epoch decision exactly for nested eligibility and nonincreasing sizes. A separate small-instance and dense-grid checker allows unordered sizes. The paper proves when a byte overhead can only reduce the optimal count and gives a counterexample to the same intuition for outage exposure.

## What changed the decision

The 72 paired scenarios use measured DER sizes with **modeled** clients, placement prices and outages. All numbers below are reductions in the comparator's worst-case cost, excluding the common cost of publishing the complete list.

| Comparator for full replanning | Strict gains | Median | Maximum |
| --- | ---: | ---: | ---: |
| Best plan assuming no missing variant | 68/72 | 3.38% | 15.33% |
| Best single addition, deletion, exchange, unchanged plan or complete-only | 57/72 | 0.53% | 1.42% |
| Best at the original count or complete-only | 36/72 | 0.16% | 9.81% |

The one-edit benchmark captures much of the gain on these schedules. With a change of signing key, first establish which complete caches still qualify. A delta cannot make an incompatible base usable. The experiment assumes a managed catalogue, same-key histories and an always-available current complete list. It does not measure production traffic, test certificate paths, specify Web PKI deployment or establish a security improvement.

## Reproduce locally

Use this directory as the working directory. The scripts make no network requests. Use Python 3.10 or newer with assertions enabled and Bash on a Unix-like system. The recorded run used Python 3.12.16. On systems with GNU coreutils, verify the release before rebuilding.

```sh
sha256sum -c SHA256SUMS
bash test.sh
```

The default suite checks the archived DER measurements with an independent encoding calculation, evaluates individual failure combinations, recomputes the coarse grid, enumerates every admissible menu, checks the alternative benchmarks and compares exact rational breakpoints. It summarizes the archived dense scores without recomputing dense optimality.

For a full replay, use a C compiler and OpenSSL development headers with Ed25519 and ML-DSA support, Python cryptography with ML-DSA support and a C++17 compiler. The tested versions were OpenSSL 3.5.10 for C and cryptography 50.0.0 with OpenSSL 4.0.1 for the second signature check. These share an implementation family. The optional last command needs the three source files described in [PROVENANCE.md](PROVENANCE.md) and the openssl command.

```sh
SIGN=1 DENSE=1 bash test.sh
SIGN=1 DENSE=1 bash test.sh /path/to/archived-fixtures
```

Each complete signing pass generates fresh in-memory keys and 3,276 objects. The additional stream pass checks signatures over parsed signed bytes. Exact lengths and counts reproduce even though keys and signatures change. Temporary compilers and dense calculations can require several minutes. To rebuild the typeset paper with pdfLaTeX and BibTeX, including geometry, amsmath, amssymb, amsthm, microtype, booktabs and hyperref, run `sh paper/build.sh`. PDF timestamps may change.

## Reading the artifacts

- [measure.c](measure.c) generates complete and delta CRLs and checks decoded status reconstruction. [measurements](measurements/) contains lengths, entry counts and release counts. A base of zero marks a complete list.
- [planner.py](planner.py) returns net savings and zero-based indices for integer prices and nonincreasing lengths. [study.py](study.py) produces [results.json](results.json) with actual base numbers. The field `fail` selects the optimization objective. A false value optimizes for cache loss alone. Each pair records the nominal plan's score after losing its worst variant.
- [edits.txt](edits.txt) has one row per consecutive pair in results.json. The columns give optimal robust savings, best one-edit savings, best fixed-count savings and the complete-only cost. Both restricted benchmarks allow the empty menu.
- [dense.json](dense.json) covers all 136 base candidates for ML-DSA-65. [stress.txt](stress.txt) gives rational weight intervals, net savings G, damage M and chosen bases. [shifts.txt](shifts.txt) records changes in count and the associated constant overhead intervals. [report.txt](report.txt) summarizes the comparisons.
- [validation](validation/) contains independent checks of encoding, aggregation, optimality, comparators and breakpoints. The C++ implementation is a bounded verification tool for these inputs.

The [MIT license](LICENSE) applies only to original code. The paper, data, citations and third-party materials are excluded.
