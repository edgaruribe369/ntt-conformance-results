# Sources for the measured-rate inventory workload

## Chen field measurements

`chen-monthly.csv` contains 341 factual numerical values (31 monthly average
key rates for each of 11 reported links). Teng-Yun Chen et al., *Implementation
of a 46-node quantum metropolitan area network*, npj Quantum Information 7,
134, 2021. [Version of record](https://doi.org/10.1038/s41534-021-00474-3).
See Tables VII and VIII on printed pages 13 and 14 of the
[primary preprint](https://arxiv.org/pdf/2109.04736). Data span December 2017
through June 2020. These monthly averages describe active QKD operation under
a polling mechanism. They do not give simultaneous delivery across the 11
links or provide end-user demand, key-buffer stocks, or within-month totals.

The source article is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Only the numerical observations and factual column labels are transcribed.
The distributed file is byte-identical to the
[prior pinned factual transcription](https://github.com/edgaruribe369/ntt-conformance-results/blob/0cd7ac6aa78547f7aad1958f1153c1eeab6a830a/qkd-viability/data/chen-monthly.csv),
with SHA-256 `283e50cc39b39909778b3e11b9ecc574e3d2d133dbc613630df6808d8a54055a`.
Model construction takes integer floor of the displayed kbps value divided
by five. This is a normalization rule for model counts.

## IrelandQCI testbed measurements

Jerry Horgan, Niall Quigley, Bennouri Hajar, Dmitrii Briantcev, Aleksandra
Kaszubowska-Anandarajah and Daniel Kilper, *QKD Network Characterisation and
Coexistence Datasets with Standardised Performance Metrics and Experimental
Methods*, version v2. [Zenodo DOI 10.5281/zenodo.21792844](https://doi.org/10.5281/zenodo.21792844).
The deposited dataset is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
It was developed as part of IrelandQCI Deliverable D4.2 and received funding
from the European Union DIGITAL Europe Programme, grant 101091520.
The selected files contain Toshiba LE Research single-testbed perturbation
readings. The labels `baseline` and `continuous_noisy` are source condition
labels. At each of 9, 12, and 15 dB there are 105 baseline observations and 104
continuous-noisy observations, for 627 observations in total.

| Distributed file | Deposited file | MD5 of original CRLF bytes | SHA-256 of LF-normalized copy |
|---|---|---|---|
| `baseline.csv` | [characterisation_perturbation_baseline.csv](https://zenodo.org/records/21792844/files/characterisation_perturbation_baseline.csv?download=1) | `969f308788e6181380523f2931d952cd` | `f512eab1d7cac384c03cb29492061f2c40a942d8f1c7151299c07ea60a7b7b84` |
| `continuous_noisy.csv` | [characterisation_perturbation_continuous_noisy.csv](https://zenodo.org/records/21792844/files/characterisation_perturbation_continuous_noisy.csv?download=1) | `5c3edcff522f0df8c8d96f46e8c18780` | `40a0a47b47fe14797ba58878c9abc3a2dd444bfc7710257264b5e69a3e22eaa0` |

File names and CRLF line endings were changed for redistribution. Reinstating
CRLF gives the original Zenodo file checksums. The CSV values, order and
headers are otherwise preserved. Model construction uses only the
`SecureKeyRate_bps` values, scaled by integer floor after division by
100,000. The files contain no per-row timestamp, so three consecutive rows
form an ordered observation block without assuming a physical sampling
interval or treating distinct device settings as coexisting links. All
rates assigned to the modeled links give hypothetical integer receipts.

## Scope

The two sources are analyzed separately, with different normalizations.
Each model uses hypothetical network routes, opening stock, capacity, demand
and causal observation contracts. The Chen and IrelandQCI readings provide
heterogeneity and variation for these models. The models provide no estimate
of actual QKD throughput, real demand, network-level failure rate, or
cryptographic security. Both datasets remain outside the MIT license for
original project code.
