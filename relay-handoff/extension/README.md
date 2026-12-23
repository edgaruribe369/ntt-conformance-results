# How soon can a key relay change routes again?

**[Read the full revised paper](Relay-Handoff-v2.pdf)** · [Source and references](paper/main.tex) · [BibTeX](../../papers/cite/Relay-Handoff-v2.bib) · [RIS](../../papers/cite/Relay-Handoff-v2.ris)

Edgar Uribe · Second edition · 23 December 2026

[Original handoff paper](../Relay-Handoff.pdf) · [Solver](repeat.py) · [Replays](field.py) · [Independent checks](check.py) · [Witness schedules](results.json)

**Three rehearsals can pass and a fourth can still exhaust the store.** In a replay of one measured railway key-rate series, the modeled storage that supports any single transition also supports every schedule of up to three transitions with at least three hours of rest. A particular four-transition schedule requires 2.32% more. The precise number of transitions depends on how the final observation interval is charged.

There is also a cost to requiring too much recovery. Waiting for the stock to return to its undisturbed level before each switch needs a minimum uniform rest of 36,791 seconds on that trace. Guaranteeing service for any number of transitions in the same record needs only 18,371 seconds. This gap motivates testing a service guarantee directly. Neither interval is an operational recommendation.

## 1. An engineering question

[ITU-T Y.3804 §8.1](https://www.itu.int/epublications/publication/itu-t-y-3804-2025-04-quantum-key-distribution-networks-control-and-management) covers relay routing and consumption and stock information. [ITU-T Y.3830 §8.2](https://www.itu.int/rec/T-REC-Y.3830/en) addresses key supply protection at the management layer. [Mendez et al. (2026)](https://doi.org/10.3390/e28020219) describe a switching coordinator with link buffer and rate monitoring. [Lauterbach, Mehic and Voznak (2026)](https://doi.org/10.1016/j.osn.2026.100878) model reserve-aware relay assistance with admission checks on each hop.

Consider a narrower planning question. If the same shared store pays for repeated make-before-break transitions, what uniform rest between successive overlaps suffices to cover **every** permitted schedule? We assume switches between already authorized routes, with identical ordinary charges on that store. Neither a particular duration nor a duplicate charge is implied by the standards. A continuity promise never authorizes an ineligible route.

## 2. Model

On a strictly increasing clock $t_0,\ldots,t_n$, let slot $s$ run from $t_{s-1}$ to $t_s$. Ordinary deficit $g_s$ is demand minus receipts. A full initial capacity $B$ and discard of overflow give depletion $w_0=0$ and

$$
w_s=\max(0,w_{s-1}+z_s).
$$

Here $z_s=g_s$ ordinarily. Each selected overlap adds a nonnegative charge $e_s$ in its slots. There is no expiration and demand nets against receipts within each slot. Service fits if $w_s\le B$ at every boundary. By induction, depletion is the largest suffix sum, allowing the empty suffix. Thus capacity is the largest contiguous sum, including zero.

Candidate $i$ covers slots $c_i+1,\ldots,d_i$ with $c_i<d_i$. Candidates are ordered by increasing start and nondecreasing end. For example, every measured start maps to the first boundary at least 600 seconds later. An event $i$ can precede $j$ if $t_{d_i}+r\le t_{c_j}$, where $r\ge0$ is the rest from the end of one overlap to the start of the next. Events cannot overlap each other. The ordinary process continues during rest. Count zero is allowed.

### Three quantities per event

Write $G_b=\sum_{s=1}^b g_s$. In the trace modified by event $i$ alone, let $M_i$ be the required capacity, $H_i$ the maximum suffix of the prefix ending at $d_i$, and $J_i$ the maximum prefix of the suffix starting immediately after $c_i$. All maxima admit zero. Define

$$
A_i=H_i-G_{d_i},\quad V_i=J_i+G_{c_i},\quad E_i=\sum_{s=c_i+1}^{d_i} e_s .
$$

The [parent algorithm](../handoff.py) composes segment total, maximum prefix, maximum suffix and maximum contiguous sum. Precompute ordinary suffix summaries. Sweep an ordinary prefix and a queue of charged overlap slots. The start and end pointers each advance at most $n$ times. Composing the prefix and queue gives $H_i$, the queue and suffix give $J_i$, and all three give $M_i$. Preparation costs linear time and space on the ordered grid.

## 3. Exact certificate for repeated transitions

**Theorem.** For any nonempty compatible schedule $S$, required storage equals the larger of the greatest isolated requirement among selected events and the following maximum over distinct ordered pairs in $S$.

$$
\max_{i<j,\ i,j\in S}
\left(A_i+V_j+\sum_{i<k<j,\ k\in S} E_k\right)
$$

Ignore an empty pair maximum. With no selected events the ordinary trace determines capacity.

**Proof.** A contiguous segment meeting at most one event is covered by an isolated maximum. Otherwise let $i,j$ be the first and last selected events it meets. Its first part through $d_i$ is bounded by $H_i$. Its final part after $c_j$ is bounded by $J_j$. Its middle has ordinary sum $G_{c_j}-G_{d_i}$ plus every selected interior increment. Adding these bounds gives the displayed expression.

For the reverse inequality, every isolated maximum is attained or exceeded because all other charges are nonnegative. For a pair, concatenate the maximizing suffix at $d_i$, the complete intervening block and the maximizing prefix after $c_j$. Any additional outer events that intersect these pieces can only increase their value. The pieces are contiguous even if either extremum is empty. Thus storage must cover the pair expression as well. This proves equality.

### Scan without enumerating schedules

Put $i\prec j$ when the rest constraint holds. Let $D_j$ be the largest score of an unfinished chain ending at $j$, with the first event contributing its $A$ and each subsequent event contributing its $E$. Then

$$
P_j=\max_{i\prec j}D_i,\qquad D_j=\max(A_j,P_j+E_j).
$$

An empty predecessor set gives $P_j=-\infty$. The answer for arbitrary count is the largest ordinary or isolated requirement or any $P_j+V_j$.

**Proof.** A chain starts at $j$ or extends a chain ending at a compatible predecessor. To close a crossing at $j$ use $V_j$ in place of $E_j$. The theorem shows these are exactly the necessary candidates. Each is realized by the chain choices, so recording predecessors returns a schedule attaining the answer. Compatible predecessor sets are nested prefixes. Advance one pointer and retain the largest score admitted so far. Preparation and scan together cost $O(n)$ time and space on a grid with at most one candidate per boundary.

For an upper bound of $K$ events start with $D_j^{(1)}=A_j$. Each next layer uses predecessor values from the previous layer and the same start option. Closing against layer $k$ admits at most $k+1$ events. This costs $O(Kn)$ time and $O(n)$ space for costs or $O(Kn)$ for witness links. This is an adaptation of [weighted interval scheduling](https://introalgorithmsfall25.cs.jhu.edu/schedule/Lectures/Lecture12/lecture12slides-Dinitz.pdf) with different opening, internal and closing contributions. No priority claim is made for the underlying dynamic programming.

Increasing $r$ removes schedules. If capacity covers every single event, binary search for the least whole-second rest between zero and one second beyond the candidate start span. Otherwise no rest can guarantee arbitrary count. The upper bound excludes every pair. A returned rest can still be too long to admit a second event within a short record.

## 4. A stricter recovery policy

Suppose the operator wants every event to start with exactly the stock it would have had under ordinary traffic. Let $w_b^0$ be ordinary depletion and $R_j=w^0_{c_j}-G_{c_j}$. For a fixed rest, this policy holds for every schedule exactly when

$$
\max_{i\prec j} A_i \le R_j \qquad \text{for all }j .
$$

**Proof.** If only $i$ occurred previously, depletion before $j$ equals the maximum of ordinary depletion and $H_i+G_{c_j}-G_{d_i}$. This follows by splitting suffixes according to whether they cross $d_i$, and using nonnegative charges. Therefore failure of the inequality gives a two-event counterexample. Conversely if every event begins at ordinary stock, it ends with its isolated depletion. Applying the same test to the next event proves the property by induction. One running maximum checks the condition in linear time.

At capacity covering all single events, this recovery condition is sufficient. A schedule can, however, run safely below ordinary stock. The exact all-count threshold can therefore be strictly shorter. This comparison uses ordinary stock at the same time, which itself need not be full.

## 5. What changes in the railway replay?

We use [Jiří Weiss’s normalized railway QKD rates](https://doi.org/10.5281/zenodo.15873852), credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and the [2026 experimental article](https://doi.org/10.1007/s11128-026-05215-z). We treat each series separately, from 24 January to 13 February 2023. We hold either the earlier or the later observed rate across each gap. Modeled demand is 0.95 normalized units per second, doubled during overlap. No customer demand, switches, shared path or outages were observed.

One experiment charges through the first measured boundary at least 600 seconds after the start. A control charges exactly 600 seconds, splitting intervals at every candidate end and keeping constant rates inside each interval. In both cases starts remain on the original grid. There are 16,549 COW and 11,046 T12 candidates. Decimal volume is computed in billionths of a normalized rate-second. The rates cannot be converted here to absolute numbers of secret keys.

Each row first takes $B_1$, the minimum capacity in normalized rate-seconds covering every single event. The next three columns give the shortest uniform end-to-start rest in seconds guaranteeing coverage for at most two events, any count, or exact restoration of ordinary stock by every start. The final pair holds capacity fixed across assumptions at 2,100 for COW or 1,100 for T12, rounded test budgets above the single-event maxima.

| Series | Hold | End | $B_1$ | Pair | Any count | Restore | Fixed budget pair / any |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| COW | Earlier | Boundary | 1,948.17 | 10,381 | 18,371 | 36,791 | 8,311 / 18,141 |
| COW | Later | Boundary | 2,045.12 | 10,381 | 18,371 | 37,971 | 9,621 / 18,241 |
| COW | Earlier | Exact | 1,634.67 | 11,661 | 17,471 | 32,161 | 3,691 / 15,961 |
| COW | Later | Exact | 1,731.62 | 11,241 | 17,011 | 34,871 | 5,561 / 16,031 |
| T12 | Earlier | Boundary | 1,081.48 | 43,141 | 43,141 | 49,201 | 40,971 / 40,971 |
| T12 | Later | Boundary | 1,060.11 | 43,141 | 43,141 | 51,061 | 43,141 / 43,141 |
| T12 | Earlier | Exact | 777.48 | 39,751 | 39,751 | 46,271 | 22,911 / 23,011 |
| T12 | Later | Exact | 746.55 | 42,391 | 42,391 | 47,511 | 27,971 / 27,971 |

All thresholds refer to integer-second policy settings on a finite, irregular clock. A threshold one second past a gap disallows that particular pair of start and end boundaries. It does not measure a device's physical recovery to the second.

### A small witness

In COW, earlier hold, boundary ends, the first three event-count limits all require exactly 1,948.16889163 units at three hours of rest. Four starts at zero-based observation indices **1162, 1278, 1385, 1491** require 1,993.340119385. Their durations are 775, 760, 660 and 660 seconds. The three rests are 12,190, 11,030 and 10,890 seconds. An unrestricted worst-case schedule with 145 events requires 15,078.20 units. This last number describes a selected extreme across the record, not typical consumption.

At exactly 600 seconds, the same earlier hold with its smaller $B_1$ can already fail with two events at three hours. The fourth-event threshold is sensitive to accounting. The gap between pair testing and arbitrary-count protection survives all four COW comparisons even at fixed capacity. On T12 at $B_1$ the pair and all-count thresholds coincide in every row. An operator cannot infer which regime applies from a single event.

## 6. Falsification and use

For a proposed policy, first check that the modeled extra consumption is real and that ordinary costs are shared and unchanged. If no additional charge occurs, the ordinary capacity covers every schedule. With independent stores and fixed routes, apply the same schedule constraint to each store and take the largest required rest. A universal guarantee must hold on each, even if each has a different worst schedule. Changes in generation caused by switching, route-dependent ordinary costs, key expiration, incomplete initial stock and other simultaneous loads require different models.

For prospective validation, freeze a budget and timing rule before opening a later aggregate record. Verify the recorded initial stock. Compare the rule's predicted service coverage with observed receipts, duplicate charges and depleted stock. Separate decisions that fit historically from predictions that survive this later test. Never delay a mandatory protective action on the strength of a replay. There is no future supply guarantee here.

## 7. Reproduce

Use Python 3.12 in this directory with the [parent solver](../handoff.py) and [digest-checking parser](../rates.py) preserved. Place the two original files named data_COW.txt and data_T12.txt under inputs, preserving line endings. No network is needed once present.

~~~sh
set -eo pipefail
python3 -B check.py
python3 -B field.py inputs | cmp - results.json
python3 -B check.py inputs
~~~

The short tests enumerate 3,110 instances on the specified small grid and 1,300 seeded irregular instances, spanning 60,945 schedules. They check storage, inversion, recovery and witnesses. The full replay checks returned schedules by direct inventory simulation, including failing schedules one second below each $B_1$ threshold. A separate dynamic program reproduced all 32 capacities at three hours. It carries the greatest depletion at each eligible boundary and considers waiting one slot or executing the entire transition plus imposed rest, recording intermediate peaks. At a fixed boundary and count the greater depletion dominates by monotonicity of the inventory recursion. This checker uses no crossing decomposition.

In the [results](results.json), “exact” selects exact ends, “starts” are zero-based original observation indices, “limit” is the maximum event count with null for unrestricted, and “fixed_gaps” gives pair then unrestricted thresholds at fixed capacity. Times are seconds. The [parent MIT license](../LICENSE) applies to the original code. The manuscript and third-party data have separate terms.

## Build the paper

Run two passes of pdflatex on main.tex in the paper directory with TeX Live, Latin Modern and the AMS packages. The source includes the references. For the first edition's experiments follow the [original instructions](../README.md). All new calculations run locally.
