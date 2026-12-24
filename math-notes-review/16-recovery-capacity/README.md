# How Fast Must Standby Service Arrive?

**Edgar Uribe · Working paper 16 · 23 December 2026**  
Delivery limits and advance notice for encrypted archive recovery. AI-assisted working paper pending author and external review.

[Manuscript](main.pdf) · [LaTeX](main.tex) · [Research comparisons](PRIOR-WORK.md) · [BibTeX](https://github.com/edgaruribe369/ntt-conformance-results/blob/main/papers/cite/Recovery-Capacity.bib)

How many standby positions can a key migration safely rely on? A pool of credits can be large enough overall yet arrive too slowly to protect a scheduled retirement. In the synthetic 1,792-record example, no rate below 112 can cover one lost date. At 112, the minimum pool is 288 credits with same-day disclosure, or 224 with one date of reliable notice. Raising same-day service to 160 also attains 224.

The paper derives the least cumulative calls at every information history, a polynomial dynamic program for same-day disclosure, and an exact family where two-date windows can still require many dates of warning.

Section 9 allows fixed and movable service together. If a credit costs 2.5 fixed positions, buying 128 of each costs 448 units. At rate 112, a date of notice is then worth eight units versus 160 under a movable-only contract. Both services must be independently available during ordinary outages.

## Reproduce

Run from this directory using Python 3.11+ in ordinary mode. Checks need only the standard library and the sibling [Paper 13 timing snapshot](../13-key-retirement/local_trial.csv).

```sh
python3 -B audit.py
python3 -B delivery.py --check
python3 -B study.py --check
python3 -B reserve.py
python3 -B mixed.py
```

- [mixed.py](mixed.py) checks the joint purchase theorem against explicit games and replays the six-window inventory with earliest-deadline selection.
- [reserve.py](reserve.py) implements the policy and returns witness histories. Date numbers start at one. Each job triple gives the first date, last date and number of unit jobs.
- [audit.py](audit.py) checks small games by enumerating actual job subsets and compares cumulative calls with direct difference constraints on disclosure histories. It also exercises the two-date family.
- [study.py](study.py) rebuilds the five CSV tables and both LaTeX drawings. The check flag compares bytes in memory. Omit it to regenerate. Compile with `tectonic main.tex` after installing Tectonic and its fonts and packages.
- [delivery.py](delivery.py) validates the saved measurements. To collect separate timings locally, install the optional PyCA cryptography package (tested with 50.0.2), then run `python3 -B delivery.py --run new.csv` with an unused filename. Inspect with `python3 -B delivery.py --check new.csv`. Timings will vary.

## Evidence and scope

[delivery.csv](delivery.csv) contains 40 blocks of eight lots of 256 synthetic records timed on one local host, with verified restores. [budgets.csv](budgets.csv) reports observed completion counts for 151 time limits and projections from Paper 13. The remaining outputs model hypothetical capacity and workloads. See [frontier.csv](frontier.csv) for the rate sweep, [service.csv](service.csv) for service histories, [paired.csv](paired.csv) for short windows and [scale.csv](scale.csv) for larger examples.

The model assumes complete job windows known at the outset, reliable disclosures and protected delivery independent of ordinary outages. Measure those guarantees before applying the results. A local benchmark cannot establish a cloud service guarantee or justify deleting a key.

