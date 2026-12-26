# When Should an Encrypted Message Split?

**Recipient Grouping After Migration to ML-KEM**  
Edgar Uribe · December 25, 2026 · Research preprint

[Read the PDF](paper/CMS-Partitions.pdf) · [Proofs and LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](CMS-Partitions.bib) · [Data provenance](PROVENANCE.md)

A distributor uploads a complete encrypted object once. Every recipient downloads that entire object, including the records for everyone in its group. When per-recipient records grow, the same distribution policy can waste bandwidth even if it was optimal before migration.

## What the results mean

- The measured records occupy 475 bytes for a particular RSA-3072 OAEP control and 1,224 for ML-KEM-768. Both sides of the cost comparison use **ML-KEM-768**. Only the grouping changes.
- Under the paper's specific assumptions the largest possible reduction from revising an old optimal plan is **16.061%** rounded. Three recipients and a 1,424-byte payload attain the exact bound at an upload price of 76/61.
- The largest aggregate reductions across 18 modeled scenarios per historical histogram were **6.06%** for Enron core and **5.80%** for the European institution proxy. The historical observations supply group sizes only. No operational savings were measured.
- A rule using 101 bytes of fixed overhead matched exact cost on all 36 replays. Within this homogeneous profile the exact optimizer can save less than **0.379%** of that rule's cost.

The result assumes one to 39 recipients, payloads of one byte through one MiB, and upload prices above zero through 16 times the download price. A service with recipient-specific delivery, different algorithm parameters, or a per-object fee needs a different calculation.

## Try the offline calculator

Use Python 3.10 or newer. The arguments are recipient count, payload length in bytes and upload price relative to a download byte. Integers, decimals and fractions work for the price. The calculator only uses these three numbers.

```sh
python3 -B compare.py 3 1424 76/61
python3 -B compare.py 10 5837 4
```

The first example gives the following outcomes in bytes. The group entries show the size of each envelope's recipient list.

| Grouping | Group sizes | Upload | Total download | Other identifier appearances |
| --- | --- | ---: | ---: | ---: |
| Inherited | 3 | 5,197 | 15,591 | 6 |
| Approximate and exact | 1, 1, 1 | 8,247 | 8,247 | 0 |

Only compare groupings for recipients who may see each other's identifiers. Apply separate authorization and confidentiality policies first. This tool does not design Bcc handling, enforce access rules, validate certificate chains or recommend algorithms. The fixture code is for local measurements only. It provides no sender authentication, production key handling or secure-erasure guarantee.

## Reproduce

Run from this folder on a Unix-like system with Bash and Python assertions enabled. The first command uses GNU coreutils. Run it before rebuilding the timestamped PDF.

```sh
sha256sum -c SHA256SUMS
bash test.sh
FULL=1 bash test.sh
```

The default suite requires only the Python standard library and Bash utilities. It checks archived wire sizes, the sharp example, calculator boundaries, rational-price cases, mixed-width partitions, the interval sweep and the historical replays. The full suite adds an independent C++17 direct scan and regenerates all measurements with fresh local keys. It needs a C++17 compiler named c++, OpenSSL CMS, /dev/stdin, and Python cryptography with ML-KEM support. Tested on Linux using Python 3.12.16, cryptography 50.0.0 linked to OpenSSL 4.0.1, and OpenSSL CLI 3.5.10. Allow several minutes. No network calls are required. Only public test certificates and a local ciphertext are temporarily written by the fixture. The RSA decryption key is piped to OpenSSL.

The upstream numeric files are optional. Follow [the pinned source instructions](PROVENANCE.md) and supply the Enron file and then the European edge list as arguments to test.sh to check both histograms. The distributed histograms contain no addresses or message text.

Build the paper with `sh paper/build.sh` using pdfLaTeX and BibTeX with geometry, AMS packages, booktabs, microtype and hyperref. The distributed PDF has a separate hash from any later build.

## Experiment map

| Files | Purpose |
| --- | --- |
| [plan.py](plan.py), [compare.py](compare.py) | DER length, balanced plan, mixed bounds and numeric example |
| [fixture.py](fixture.py), [measure.py](measure.py), [measurements.csv](measurements.csv) | Local object creation, measured sizes and counts of successful plaintext recovery |
| [sweep.py](sweep.py), [sweep.txt](sweep.txt) | Each line gives upload price, maximum fractional reduction, recipients, payload, old and new counts, before and after costs, changed counts, reversals and number of intervals evaluated |
| [replay.py](replay.py), [replay.csv](replay.csv) | For each histogram, payload p and price a, report total upload, total download, other identifier appearances and number of objects. Cost equals a times upload plus download |
| [summary.py](summary.py), [summary.txt](summary.txt) | Strict improvement counts and maxima by baseline, then equal-price percentages versus shared, inherited and better endpoint |
| [validation](validation/) | Separate DER reader, unrestricted recurrence, direct C++ sweep with tie sensitivity, exact type-count solver and exhaustive mixed checks |

The replay labels one and individual mean one shared object and one object per member. Endpoints chooses the cheaper of these for each group size. Inherited retains the best control grouping. Retuned optimizes actual new lengths. Affine optimizes the fixed-overhead approximation. Ties favor fewer objects.

The [MIT license](LICENSE) applies only to original code. The paper, data, citations and third-party materials are excluded.
