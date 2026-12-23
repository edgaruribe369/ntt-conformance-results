# When Can Classical Signing Stop?

[Edgar Uribe](https://github.com/edgaruribe369) · Working paper · 23 December 2026

[Paper](Signing-Retirement.pdf) · [LaTeX](paper/main.tex) · [BibTeX](../papers/cite/Signing-Retirement.bib) · [RIS](../papers/cite/Signing-Retirement.ris) · [Checksums](SHA256SUMS)

A publisher may already require post-quantum approval for every new release while still needing classical signing capacity. A separate decision governs how to preserve older material. The paper gives exact minimum-cost plans for two families of credentials with minimum counts of classical, successor, paired and distinct approvers.

In a modeled five-person committee requiring five distinct approvals and at least three successor signatures, removing classical signing raises the minimum payload from 10,055 to 16,545 bytes. The calculation counts raw signatures. It assumes uniform costs within each family and the stated seat policy.

## Reproduce

From this folder, the first three checks work offline with Python 3.12 and its standard library.

```sh
python3 -B policy.py | cmp - plans.json
python3 -B test_policy.py | cmp - checks.json
python3 -B inventory.py | cmp - inventory.json
```

The test compares 155,812 policy cases against enumeration, including absences and overlapping seats. The inventory classifies the validity intervals in [windows.json](windows.json) at each revision's recorded time. [manifest.json](manifest.json) identifies 20 public [production](https://github.com/sigstore/root-signing) and [staging](https://github.com/sigstore/root-signing-staging) Sigstore source files. To re-extract the intervals and check the source digests, run the optional networked replay.

```sh
python3 -B inventory.py --inputs local --download | cmp - inventory.json
```

The 145 observations include repeated entries. An ended interval can be needed for historical validation. This inventory does not determine an active verifier's policy.

## Local signatures

Run `python3 -B sign.py` with Python cryptography 50.0.0 and a CLI with Ed25519 and ML-DSA-65 support. The recorded run used the package's OpenSSL 4.0.1 backend and the OpenSSL 3.5.10 CLI. Check [signing.json](signing.json) for counts and versions. Each verifier checked 600 signatures over test records with source digests. The two versions share an implementation lineage. Key pairs are generated locally. The script keeps signing keys in memory and uses temporary public files. It never signs production metadata or contacts a service.

## Terms and reproduction

The [MIT license](LICENSE) covers original test and analysis code. The paper and third-party material retain separate terms. Cite the version linked in the bibliographic record. Check local file integrity with `sha256sum -c SHA256SUMS`. To rebuild the manuscript, run `pdflatex main.tex` twice inside `paper/` with a standard TeX Live installation. PDF bytes can differ with the build environment.
