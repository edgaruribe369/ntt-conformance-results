# Published numerical inputs and use limits

Retrieved 24 December 2026. The CSV contains only numerical observations and
their factual labels, transcribed from the following published tables. It
contains no certificates, subjects, hostnames, keys, or private telemetry.
The original web pages and their text/figures are not redistributed, and
their rights are unaffected by the MIT license on the original program.

* HTTP Archive, 2025 Web Almanac, Security chapter by Vik Vanderlinden and
  Gertjan Franken (published 15 January 2026), Figure 9.6:
  https://almanac.httparchive.org/en/2025/security#certificate-authorities
  Desktop and mobile top-ten issuer shares are exactly the displayed
  percentages times 100 (basis points). Original measurements are
  HTTP Archive observations, not request or MTC counts. Both columns
  refer to substantially overlapping issuer populations.
* Yevheniya Nosyk, Internet Society Pulse, article of 8 September 2026,
  Table 1 (2025 IP X.509 certificate observations):
  https://pulse.internetsociety.org/en/blog/2026/09/lets-encrypt-ips-tracking-the-evolution-of-ip-x509-certificates/
  Exact displayed certificate counts for ten issuing organizations.
  These count issued/observed IP certificates, not unique addresses or
  successful connections. The underlying researchers describe their
  own collection; this study performs no network measurement.
* ctlogs.dev, December 2026, section "Who issues what":
  https://ctlogs.dev/blog/post-quantum-tls-certificates
  November 2026 TLS issuance by 14 named issuing organizations in millions
  (values are rounded to one decimal in source; times ten in the CSV,
  i.e. 100,000-certificate units). This is a secondary independent
  analysis of CT data. We did not obtain the source's raw CT records.
  We use only the reported counts, not any algorithm/security claims
  made elsewhere in the article.

Each source is a separate marginal distribution with a different unit and
sampling population. The experiments normalize within the listed cohorts,
excluding all unlisted issuers. Rows are not combined into a single population.

The study treats each listed cohort as a hypothetical MTC CA leaf, not a real
MTC CA deployment. In particular, the Web Almanac issuer labels include
intermediates of the same operators. The public shares/counts provide only
relative workload weights. Modeled landmark cadence, expiration, age weights,
complete-metadata cutoffs, missing local holdings, hierarchy, OID assignments,
byte budget and coverage are synthetic. An issued certificate's count is
not its observed connection frequency. Different data inputs are sensitivity
controls, not independent current MTC traffic traces.

For each modeled scenario, a cohort's exact source weight times 1000 is
distributed among currently active landmark cohorts by largest-remainder
integer allocation. See study.py for all assumptions and deterministic seed
mapping. No data beyond these public tables are needed to reproduce the study.
