# Build the offline convergence kit

Edgar Uribe

From the root of a trusted [research repository checkout](https://github.com/edgaruribe369/ntt-conformance-results), run the following command with Python 3.10 or later and the standard library, including zlib. Use a new output filename. Omit `--output` to validate without saving the ZIP.

~~~sh
python3 -B release-lab/artifact/build_kit.py --output convergence-kit.zip
~~~

The builder creates a temporary extraction, checks the SHA-256 manifest, runs the five test suites and compares the regenerated reports. It saves the ZIP only after success. To repeat the checks later, extract the ZIP, enter `convergence-kit` and run `python3 -B verify.py`. See [the kit guide](KIT.md) for the questions covered, attribution and source links.

The package includes only named source files, reports, licenses, documentation, tests, the manifest, verifier and three public fixtures. It strips alternate development paths, adjusts links to unbundled sources and normalizes CRLF to LF. Fixed ordering, timestamps, permissions and compression settings make ZIP bytes reproducible with the same files and Python/zlib toolchain. The uncompressed hashes also allow comparisons across toolchains.

## Optional checks and alternate layouts

- If the study tables are absent, add `--studies /path/to/public-checkout/studies/2026-12-22`. The required relative paths are `pool-study/observed.csv`, `hops-study/observed.json` and `retry-study/holdout/cases.json`. A second checkout can read these directly from the first.
- Add `--fair-merge /path/to/fair-merge` to verify the original model-count derivation against [the pinned input](https://github.com/edgaruribe369/fair-merge/tree/e53bcd42782d0595d01eac2cd629a3789c4d347e). This optional step uses the full repository's cohort reader and 24 recorded source digests. The resulting kit still requires only the derived counts.

Original code © 2026 Edgar Uribe, [MIT](LICENSE). The [study terms](https://github.com/edgaruribe369/ntt-conformance-results/blob/bc257a90f9dd498e7da88b9ec1b855264b900210/studies/2026-12-22/README.md#cite-these-results) distinguish research data from test code. This directory supplies a local builder. It grants no new redistribution rights to the study fixtures.
