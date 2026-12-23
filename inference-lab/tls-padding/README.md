# Padding TLS Records Under Distribution Shift

[Edgar Uribe](https://github.com/edgaruribe369) · 22 December 2026 · [Working paper](TLS-Padding.pdf) · [LaTeX](paper/main.tex) · [BibTeX](../cite/TLS-Padding.bib) · [RIS](../cite/TLS-Padding.ris) · [Advisory review](ADVISORIES.md)

A service sends one or two signed items per response. Each item carries both an Ed25519 signature and an ML-DSA-65 signature. Both must verify. The service may add bytes inside the encrypted application frame to keep the distribution of TLS record lengths independent of a private group.

**The practical question** is how many bytes a service needs when live traffic has changed since the reference samples were collected. The test uses local TLS 1.3 endpoints and real cryptographic operations over synthetic responses. It changes no cryptographic primitive.

## Results to check

- **Section 4** gives the exact worst-case total variation diameter at a fixed probability of releasing every short record when all inputs are short. For pairs, preserving all short records at that endpoint gives a best possible worst-case diameter of 1 − (1 − δ)⁴, where δ bounds each group's rate error.
- **Sections 5–12** solve the case of an unknown common multiplier on the short-response probabilities. Two additional reference bits per pair change the optimum for three or more groups. Section 8 gives the sampler. Its worst-case diameter is also optimal under additive uncertainty.
- **Sections 15–17** report five scenarios, 63,488 responses, 380,928 encrypted application records and 1,065,420 successful signature verifications. These totals count each input scenario once, across six policies.
- In the heterogeneous ten-group experiment, the scaled rule reduced measured TLS record bytes by **2.40%** relative to the best rule under the smaller sample budget and the same scale-parity requirement. The exact model predicts **2.32%**. Both rules have identical length distributions across private group pairs under this scale model. Scaled used 35.68% more bytes than unpadded TLS, whose TV diameter was 0.4176.
- In a separate mixed-shift experiment the scaled rule used about 32 fewer bytes per response than product, with diameter increasing from 0.1362 to 0.1410. The common-multiplier assumption matters.

The theory assumes fresh independent observations. It protects the distribution of ordered lengths across groups. It excludes timing, session setup, packetization, reference acquisition, recipient behavior and other metadata. The server must be able to wait for two responses. Sample acquisition and CPU costs are outside the byte comparison. The analysis provides no CVE remediation, deployment guarantee or claim of novelty priority.

## Run the mathematical tests

The [parent test suite](../README.md) runs four offline checks for this paper with Python and the parent dependencies. Keep the [many-group controllers](../multigroup-routing/) and [aggregate frequencies](../count-privacy/frequencies.json) in their sibling directories.

| Program | Check |
| --- | --- |
| [bonus.py](bonus.py) | Exact scaled controller, coefficient checks, integrated probabilities, diameter grid and endpoint cases |
| [compare.py](compare.py) | Full and balanced matched controllers, two baselines and fitted shift comparisons |
| [certificate.py](certificate.py) | Integer certificate for the earlier balanced pair implementation with 1,723,356 cases |
| [paired.py](paired.py) | Independent reconstruction of paired savings from the follow-up seed and measured record sizes |

To try the scaled sampler with synthetic bits from this directory, use the following code. The first input is short, the second is long. A zero in the returned mask calls for the longer frame. Reference rows are independent pairs, one row per group.

```python
from bonus import release

mask = release((0, 2), (1, 0), [[1, 1], [1, 0], [0, 1]])
assert mask in ((0, 0), (1, 0))
```

## Reproduce the cryptographic experiment

Run locally from this directory with a Python build supporting TLS 1.3 and a cryptography backend supporting ML-DSA-65. The two runs take several minutes. No network service, credential, input file or external certificate is needed. The test creates ephemeral keys and an explicitly trusted local test certificate. The simulation seed only controls synthetic traffic and controller choices.

```sh
python3 -B wire.py > local-wire.json
python3 -B wire.py --heterogeneous > local-heterogeneous.json
python3 -B plot.py
```

Compare [wire-results.json](wire-results.json) and [heterogeneous-results.json](heterogeneous-results.json) with your local outputs. Environment labels can differ. The script expects one encrypted application record per write and a measured 22-byte expansion. A different record layout requires re-evaluation. The figures are rebuilt from the formulas and archived results.

The [MIT license](LICENSE) covers the original test code. The paper, figures and LaTeX are separate works by Edgar Uribe. The optional classifier cross-check uses aggregated rates derived from [Larson et al., CLINC150](https://aclanthology.org/D19-1131/) under [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/).
