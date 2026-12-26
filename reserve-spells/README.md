# When the Collection Clock Moves
## Certifying Low-Reserve Duration in Quantum Key Distribution

Edgar Uribe · Research preprint · 25 December 2026

[Paper](paper/Reserve-Spells.pdf) · [Proofs and source](paper/main.tex) · [Bibliography](paper/references.bib) · [BibTeX](Reserve-Spells.bib) · [Input credits](PROVENANCE.md)

What happens if the archive was designed for five-minute collection batches starting on the hour, but a collector starts grouping records at a different time? A loss may then remove a different set of observations. This project computes how long inventory could have stayed below a reserve floor and how few snapshots can certify a given duration after loss.

Across six modeled scenarios, planning ahead for every alignment cost **zero to two extra records** compared with the known-clock minimum at the same target. Keeping a specified UTC-optimal selection and adding reports later required **9 to 56 additions**. This depends on the chosen optimum. In three cases an equally small selection could avoid the additions entirely. Repair assumes access to the original source.

The study uses real railway QKD timestamps and normalized rates. The stock balances, continuous change limit, thresholds and losses are assumptions. A possible low balance does not show a service outage. The continuous model requires an enforceable rate limit and would be inappropriate for arbitrary jumps in stored-key counts.

### Reproduce

Use Python 3.11 or later with the standard library and assertions enabled. Run from this directory. The first two commands require no external data. For the third, put both original [source files](PROVENANCE.md) in one directory. The scripts make no network requests.

```sh
sha256sum -c SHA256SUMS
sh test.sh
sh test.sh /absolute/path/to/railway-data
```

To check the reported bounds independently of the selection programs run the following commands.

```sh
python3 -B validation/certificates.py /absolute/path/to/railway-data plans.json
python3 -B validation/check_repairs.py /absolute/path/to/railway-data plans.json additions.json
```

The full suite reruns the selections and compares their outputs byte for byte. Run `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the paper. Check the supplied hashes before rebuilding, since PDF timestamps can change.

### A small example

```python
from drifting import solve, worst

# (safe start, safe end, observation time), all in seconds
v = [(0,79,39), (1,81,41), (10,90,50), (20,100,60)]
locked = (1,2,3)
assert worst([v[i] for i in locked],100,10,1) == 100
assert len(solve(v,100,41,10,1)) == 3
assert len(solve(v,100,41,10,1,required=locked)) == 4
```

[Known batches](archive_plan.py) use a nondecreasing batch identifier in the third coordinate. [Unknown alignment](drifting.py) uses nondecreasing times and a half-open blackout of width W in those time units. Safe starts and ends must both be nondecreasing, on the same scale as the horizon and duration target. Both solvers return zero-based indices or None for infeasibility. Dense sampling can make the unknown-phase state space large.

### Results and terms

- [Plans](plans.json) and [additional indices](additions.json) are verified by independent gap scans, interval lower bounds and separate dynamic programs.
- [Phase sensitivity](phases.json) checks the full circle of possible five-minute batch alignments. The durations of failing alignments have no assigned probability.
- [Test driver](test.sh) and [checksums](SHA256SUMS) cover the implementation and published results.
- [MIT](LICENSE) applies only to original code. Cite the preprint using [CITATION.cff](CITATION.cff). Credit the source data separately.
