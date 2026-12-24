# Beyond Pairing: Exact Triple Disclosure Plans for Post-Quantum CMS

Edgar Uribe · Research preprint · 24 December 2026

[Read the paper](Triple-Views.pdf) · [Full proofs and bibliography](paper/main.tex) · [Citation](CITATION.cff)

An exact tree solver computes the best partition when a managed sender may disclose up to two other authorized key identifiers per transmitted object. It uses pending fragments with three counts, and permits exact measured CMS sizes including DER length boundaries. The paper proves a sharp conditional matching guarantee for the actual three sizes; a measured ML-KEM-1024 boundary produces a counterexample to importing the additive factor two as an exact bound.

## Results

| 63,000-byte payload | Median modeled optimal pair saving | Median exact cap-three saving |
|---|---:|---:|
| ML-KEM-768 | 29.18% | 37.97% |
| ML-KEM-1024 | 28.70% | 37.14% |

These are aggregate byte-hop savings against separate full views, modeled on nine historical Internet Topology Zoo graph extracts with one synthetic endpoint at each nonroot vertex. They are not production traffic, end-to-end latency, or privacy guarantees. Both full exact replays agreed on 2,576 scenarios. Optimal triples improved pairing in 1,838 scenarios. A small-map timing control showed that compiled subprocess overhead can outweigh the computation win. Both at-scale homogeneous implementations (Python and C++) return objective values only; only the small mixed-type reference reconstructs and checks recipient groups. The proof assumes nonnegative edge weights and strictly positive encoded group sizes.

[Complete modeled rows](replay.csv) · [Summary](results.txt) · [Timing sample](timing.txt) · [Independent subset MILP status and bounds](independent.csv) · [Mixed composition controls](mixed-results.csv)

## Reproduce

This research extends the earlier [Tree-Views artifact](https://github.com/edgaruribe369/ntt-conformance-results/tree/90368125a3a14c8c19e7c29d10fe09ee0c396b18/tree-views). Use its pinned size table, simplified map extracts and pair-cost output in a local directory. No secret keys or network calls are required. From this directory assume the inputs are in the sibling directory ../tree-views, or pass its actual path to the commands. Python 3.12.16 was used, with assertions enabled. The primary scripts use only the standard library.

~~~sh
python -B verify.py > fresh-checks.txt
cmp fresh-checks.txt checks.txt
python -B bounds.py ../tree-views > fresh-bounds.txt
cmp fresh-bounds.txt bounds.txt
python -B mixed_replay.py ../tree-views > fresh-mixed.csv
cmp fresh-mixed.csv mixed-results.csv
python -B replay.py ../tree-views > fresh-reference.csv
cmp fresh-reference.csv replay.csv
python -B report.py ../tree-views > fresh-results.txt
cmp fresh-results.txt results.txt
~~~

The complete pure-Python reference replay may take several minutes on a shared environment. The optimized C++ replay jointly evaluates all eight prices per route. Compile with a C++17 compiler (tested with GCC 14.2.0).

~~~sh
g++ -O3 -std=c++17 batch.cpp -o triple-batch
python -B batch_check.py ./triple-batch > fresh-batch-checks.txt
cmp fresh-batch-checks.txt batch-checks.txt
python -B batch_replay.py ./triple-batch ../tree-views > fresh-batch.csv
cmp fresh-batch.csv replay.csv
python -B benchmark.py ./triple-batch ../tree-views
~~~

The optimized binary accepts test trees with at most 200 endpoints and eight positive, monotone size tables. It uses signed 64-bit integer arithmetic. The supplied replay uses small exact object sizes and unit edge weights. Do not supply unvalidated arbitrary numeric inputs or treat this research binary as a network-facing implementation.

For independent MILP verification use NumPy 2.3.5 and SciPy 1.17.0. The script uses a five-second per-case solver limit, so its status and bound rows may differ by machine, library version and load. Each optimal-status value must match the saved exact DP, and any returned feasible solution and dual bound must bracket that DP. The reference run had 28 independent optimum matches and eight timeouts, two of which had no useful bound.

~~~sh
python -B crosscheck.py ../tree-views > fresh-crosscheck.csv
~~~

To render the preprint, run pdflatex twice on paper/main.tex, using job name Triple-Views. See SHA256SUMS for this artifact and INPUTS.sha256 for the source-data hashes.

## Scope and attribution

Use the approach only where the sender can create the views, all recipients are already authorized, the chosen membership disclosure is permitted, and routing actually replicates full immutable objects over a fixed tree. Different policy domains must be solved independently. The composition solver is not a general per-identity policy optimizer. A shared ciphertext is linkable and grouping does not supply identifier anonymity, revocation, sender authentication or proof of protocol conformance.

The [MIT license](LICENSE) applies only to original source code. No dataset is relicensed. Network data are from Knight et al., [The Internet Topology Zoo](https://doi.org/10.1109/JSAC.2011.111002), licensed CC BY 4.0 with attribution in the preceding artifact. Cite the earlier measurement, the original dataset and this paper when using these results.
