# When DNSSEC Caches Fall into Step

**Exact Renewal Peaks and Signature Margins for Post-Quantum Planning**  
Edgar Uribe · December 26, 2026 · Research preprint

[Paper and full proofs](paper/DNS-Cohorts.pdf) · [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX citation](DNS-Cohorts.bib) · [Test suite](test.sh)

## Why this matters

A DNS operator moving to larger signatures may budget for the average volume of queries. If a signature expires before a full cache lifetime has elapsed, it can bring otherwise staggered caches together. The paper calculates how many will repeatedly refresh at the same time, and when spreading the requests over several seconds still leaves the entire burst inside one minute.

Cache synchronization is a known effect. This study derives an exact peak for repeated periodic replacements, an inverse rule for joint average and peak targets, and a condition for persistence under bounded waits and publication delays. These are results for a discrete model of continuously demanded records.

### Three different kinds of results

- **Historical records.** Across 28 daily root snapshots from January 16 to February 12, 2021, all 112 selected signature occurrences verified. Every sample had sufficient remaining validity for the full TTL at the archive time. [Measurements](inputs/observations.csv) and [source details](inputs/PROVENANCE.md) credit Tony Finch's saveroot archive. The snapshots do not measure resolver traffic.
- **Local cryptography.** Five fresh keys per algorithm reproduced uncompressed A and RRSIG record pairs of 349 bytes for RSA-2048 and 2,513 bytes for ML-DSA-44. See the [fixture](measure.py) and [lengths](sizes.csv). This count excludes DNS message framing, compression and transport.
- **Modeled stress.** In a compressed schedule, two policies produced the same 108,000 requests over 30 periods but had peaks of 3,600 and 60 in one second. A fixed one-second wait can eventually restore full alignment under the second policy. [Scenarios](stress.csv) and [summary](summary.txt) include the cases where the burst weakens.

## Calculate a schedule offline

From this folder, run the following with Python 3.12. The calculators use the standard library and send no queries.

```sh
python3 -B phase.py 3540 3600 7020
python3 -B phase.py 3540 3600 7080
python3 -B plan.py 3540 3600 3599 120
```

[phase.py](phase.py) takes the interval between new signatures, the TTL ceiling and the remaining validity at publication. Use positive integer seconds. Remaining validity must cover the interval. With one initial fetch per second for 3,600 seconds, the first example returns a mean interval of 3,540 seconds and a peak of 3,600. The second gives 3,600 and 60.

[plan.py](plan.py) takes the interval, TTL, minimum mean interval and maximum peak. It finds the smallest remaining validity at least as large as both interval and TTL. Here it returns 7,080 seconds. It also checks that one tick less fails when admissible. Computation scales with the reduced integer periods. Avoid unnecessarily fine time units.

Both calculators assume periodic replacement, zero waits, one accepted signature, independent caches and immediate refill on expiration. Do not treat a threshold as an operating margin. Check the last time a signature is actually served, allow for distribution delays and review the implications of any validity change. With a full TTL remaining at replacement, this cause of synchronization disappears. Other sources of burst load remain possible.

## Reproduce

```sh
sha256sum -c SHA256SUMS
bash test.sh
REPLAY=1 SIGN=1 bash test.sh /path/to/snapshots
sh paper/build.sh
```

The checksums describe the archived files before rebuilding. The default checks need Bash, grep, cmp and Python with assertions enabled. [fleet_oracle.py](fleet_oracle.py) replays countdowns, [inverse.py](inverse.py) tests target thresholds, and [robust.py](robust.py) checks bounded waits using explicit state graphs. [check.py](check.py) reproduces the summary and compares 36,000 schedules to the oracle.

- REPLAY=1 regenerates all 156 rows using [experiment.py](experiment.py) and checks them again with [ordered arrivals](independent_stress.py). Allow several minutes. The delay column means fixed zero, fixed one, or a uniform integer from zero through the listed value for larger entries. Publication delay is a uniform upper bound. Peak columns count requests in one second or a sliding minute within periods 90 through 119, indexed from zero.
- SIGN=1 generates new local keys, signs, verifies and compares only lengths. The optional directory argument separately enables historical signature verification. Both cryptographic paths were tested with Python cryptography 50.0.0. Follow the [archive instructions](inputs/PROVENANCE.md) to prepare the local snapshots. Omit the argument to run without upstream data.
- Building the paper uses pdfLaTeX and BibTeX with AMS packages, geometry, booktabs, microtype and hyperref. Build timestamps and fonts can affect the PDF bytes.

The [MIT license](LICENSE) applies only to original software. The paper and data are excluded. Source materials retain their own terms.
