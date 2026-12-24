# How Many HSS Subtrees Must Survive?

**Edgar Uribe — research preprint, December 24, 2026**

[Read the paper](HSS-Reserve.pdf)

Exact allocation of fresh subordinate HSS trees under nested authority scopes and a fixed maximum number of module losses before service. The proof minimizes all sorted prefix sums of per-module allocation simultaneously. The replay uses 480 public release-asset counts as hypothetical jobs and an illustrative 18-device policy; it is not observed signing demand or a production HSM measurement.

For the modeled height-5 subordinate trees and two losses, 21 upper-level positions suffice instead of 37 under independently dedicated reserves. The case fits a fresh height-5 upper root (32 positions); existing spent state must be accounted for separately. No key reuse, cloning, changes to stateful-signature security, or recovery of lost signing state is proposed.

## Reproduction

From this folder, with Python 3.12 and assertions enabled:

```sh
python -B test.py
python -B replay.py
python -B crosscheck.py
sha256sum -c SHA256SUMS
```

The independently implemented mixed-integer reference requires NumPy 2.3.5 and SciPy 1.17.0. The recorded test logs compare 24 replay objectives and verify 140,290 candidate allocations and 34,907 explicit job assignments.

For the optional local interoperability check, separately obtain Cisco's [hash-sigs reference implementation at the tested revision](https://github.com/cisco/hash-sigs/tree/77688282cbfc0070f5355efeae8d2ea2f57b9168), build its `demo` using upstream instructions, and run:

```sh
python -B capacity_check.py /path/to/demo
```

The observed 70 synthetic messages were signed and verified; upper-level indices advanced after each 32-message subtree. The demo's entropy source is not suitable for production. This check does not benchmark distributed HSMs or exercise their outage behavior. Upstream code, keys and build artifacts are not included.

See `data/README.md` for provenance and `paper/main.tex` for the complete proof, references and limitations.

Rebuild the PDF with two passes of pdflatex in the paper directory (standard TeX Live, Latin Modern and AMS packages). MIT applies to original code only; the paper and public input records have separate terms.
