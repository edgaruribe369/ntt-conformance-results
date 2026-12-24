# Revision review for Paper 12

23 December 2026 · Two focused searches for the placement and measurement extension. [Earlier review](../PRIOR-WORK-6.md) covers the scalar loss and optimal partition results.

## Pass 1. Which general results already cover the mathematics?

Searches included threshold reliability under limited independence, linear workloads and strategy queries, identifiability from table margins, and optimal recovery with bounded errors.

- [Ramachandra and Natarajan](https://doi.org/10.1137/21M1408294) and [Prékopa](https://ideas.repec.org/a/inm/oropre/v36y1988i1p145-162.html) establish substantial precedent for probability bounds. The ambiguity of low-order moments alone has no priority claim here.
- [Li et al., section 4](https://people.cs.umass.edu/~miklau/assets/pubs/dp/Li15matrix.pdf) give a linear workload support condition for the matrix mechanism. The row-space test follows directly. [Ettehad and Foucart](https://doi.org/10.1137/20M1328476) give a broad framework for optimal recovery from inaccurate data. The oscillation formula specializes elementary linear programming duality to a probability simplex.
- [Dobra et al.](https://sites.stat.washington.edu/adobra/Files/Papers/IMA_final_27_03-revised.pdf) cover contingency tables under marginal constraints. The sign-changing examples in the paper use this familiar freedom to move mass within a fiber.

## Pass 2. What is distinct about this workload?

We searched again for survival signatures, multiple component types, failure thresholds, marginal tables with a fixed sum distribution, workload rank, and quorum placement under latency constraints.

- [Coolen and Coolen-Maturi](https://maths.dur.ac.uk/stats/people/fc/Coolen-DepCos12-preprint-online.pdf) separate type-specific counts from system structure. Here sampling within each pool gives the conditional payoff directly, without a stochastic model of lifetime dependence.
- [Whittaker et al., Quoracle](https://mwhittaker.github.io/publications/quoracle.pdf) study strategy selection under performance constraints. Here the workload is specified before ingest and the optimization concerns which statistics survive.
- [Zhu et al.](https://rzhu3.github.io/publications/ton16-rzhu.pdf) study latency estimation. Their measurements support a historical, frame-level deadline calculation. We use the reported values without imputing missing latencies or inferring service health. [AWS CloudHSM documentation](https://docs.aws.amazon.com/cloudhsm/latest/userguide/key-quorum-auth-chsm-cli-crypto-user.html) gives an operational example of approval-based key controls. The placement policies are hypothetical and imply no change to those controls.

The candidate contribution is the closed formula in Theorem 11. One threshold per size, uniform draws within each pool, the proper joint margins and the distribution of the sum together determine a specific quotient dimension. The proof gives an explicit set of extra counters, a precision example and a comparison that can be decided on particular measured data despite the general ambiguity. These searches found no direct statement of the identical formula in the works reviewed. They cannot establish research priority. The result may be a corollary of broader work on hierarchical models or finite differences.

## Independent computational checks and limits

[observability.py](observability.py) imports no other project module. Run `python3 -B observability.py --check` from this directory.

| Target | Independent calculation |
| --- | --- |
| Original endpoints and signed comparison | Quadratic interpolation on all 2,300 supports, including supports with a zero mass |
| Population extension | Invert factorial moments on 99 rows, check majorants at every count for the 94 finite upper bounds, and translate the independent polynomial at the specified marginal |
| Local design at 24 sites | Eliminate polynomial coefficients from interval constraints. Check strict and weak feasibility at slope 13/5244 and the 21-counter minimum at 10 parts per million for mean 0.24 |
| Placement rank | Build integer payoff rows by convolution and eliminate modulo 1,000,003. A nonzero modular minor gives a real lower bound. The mixed-panel identities give matching upper bounds |
| Approval examples | Check pair margins, pooled histogram, signed payoffs, the parity witnesses, 729 centered products and 81 conditional ranges |
| Network data | Recompute the eight comparisons from the released count vectors or reconstruct the vectors from digest-checked upstream matrices |

The finite tests can expose implementation errors. They do not establish the asymptotic results or serve as external peer review. The source data have no measurements of key recovery.

## Source notice for the Seattle-derived counts

The following notice accompanies the [source data](https://github.com/uofa-rzhu3/NetLatency-Data/blob/a5845579654bf3b7f191d2697c0de24ec485b8e9/LICENSE).

```text
MIT License

Copyright (c) 2016 uofa-rzhu3

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
