# Reproducing the measured-rate inventory cases

Run `python -B workloads.py` to print the case counts and ranges, or
`python -B workloads.py --jsonl` for the full model input. The generator
uses Python's standard library. The standalone utility includes 51 nominal and 51 inherited fixed-policy boundary profiles. This study takes only the 51 nominal profiles and replaces stocks and capacities with boundary resources for the fractional targets below. The independent checks are under `independent/`. The rate
sources and terms are listed in [data/README.md](data/README.md).

## Scenario construction

The construction starts with either the published Chen monthly means in
the Hefei metropolitan network or the IrelandQCI Toshiba LE Research
testbed samples. Each model has three, four or five authorized paths
between the same endpoints. All paths use the trunk edge S–H. The
parallel topology continues through distinct two-edge branches from H
to T. The group topology adds a branch point G reached through one edge
shared by the first two routes. The crossing topology starts with
H–A–T, H–A–B–T, and H–B–T. Its two nontrivial shared-route sets are
`{0,1}` and `{1,2}`. Additional paths go through distinct two-edge
branches from H to T. These are model network layouts.

Each case has a receipt-free opening slot and three epochs of three
slots. Each epoch has two choices, so each case has eight scenario
paths. In the Chen cases, an epoch draws a three-month window from the
same month indices across distinct source columns. This reproduces only
the alignment of monthly aggregates. A 5-route group case would need
12 distinct source columns, so it is omitted for Chen. In the
IrelandQCI cases, one condition is applied as an epoch-wide stress
setting. Each modeled link is assigned a fixed attenuation and a
distinct index offset, then takes three rows of the corresponding CSV
group. In both datasets, windows can come from different periods or
settings across epochs. The choices do not specify a probability law.

The scalar load level `d` is the average static single-slot service
capacity across the eight modeled paths and nine receipt slots,
multiplied by 75, 100 or 125 percent, rounded down and floored at one.
Static capacity is computed from same-slot receipt bottlenecks with no
stock or recourse. The middle setting also uses alternating demand
of zero and `2d` in the interior slots. Both the opening and final
slots request `d`. Nominal cases start with `d + ceil(d/2)`
units of stock per link and capacity `d + ceil(d/2) + 2d`. The three
load levels also use different source windows and link assignments.
Comparisons by level are descriptive across those profiles.

The resulting 51 modeled profiles each have a second inventory case
designed to exercise feasibility at a boundary. These cases follow a
fixed cyclic split of individual units over routes, beginning on route 0
and carrying the round-robin pointer forward from slot to slot. Reverse
the slots from a final required stock of zero. For each link, after the
post-slot requirement `b` and the scheduled draw `u` are known, the
buffer immediately before draw must contain `b + u`. The minimum stock
before receipt `r` is `max(0, b + u - r)`. Along each scenario, the
maximum of the pre-draw requirements is the required capacity. Taking
the componentwise maximum of initial stock and capacity over the
scenarios gives the boundary inventory for the fixed policy. These
values need not be minimum among all policies.

Exact history through the current slot, history lagged by two model
slots, and no receipt history are convenient observation contracts.
`Case.observations(lag)` gives each scenario's receipt prefix at each
decision. Cases can be reproduced independently of the selected linear
solver or rounding method.

## Study-specific changing eligibility

The study takes the 51 nominal profiles, three notice contracts (lag 0, 2, 10) and two eligibility modes, yielding 306 contracts. For positive demand, `study.target()` hashes Python's `repr((notice, slot))` with SHA-256 and interprets the first eight bytes as integer c. Pair mode uses an adjacent pair starting at `(slot+c)%(m-1)`, where m is the route count. Mixed mode uses `h=2+c%(m-1)` active routes in cyclic order from `(slot+c//m)%m`. For active count h, set `q=1+(c//(m+1))%min(h-1,demand)`. Each active route receives residue q/h plus its balanced share of demand-q; assign the remaining integer units in active order. Quotas are floor and ceiling of the target; all inactive coordinates have quota zero. Zero demand has all-zero targets. These are constructed authorization scenarios, not observed customer contracts.

`rounding.actual_need` sizes integer opening stock and capacity for the fractional target by evaluating the inventory recurrence arms on each scenario. The componentwise maxima and ceilings yield feasible integer resources for this fractional policy, not a global inventory optimum. The integer feasibility oracle and all actual/certified additions are checked with exact replay. Run `python -B study.py > replay-new.csv` then `python -B study.py replay-new.csv > summary-new.txt` to reconstruct the archived comparison. The inherited fixed-boundary cases described above are not used by this study.
