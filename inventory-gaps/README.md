# How Much Decline Can Missing Key Inventory Readings Hide?

**Edgar Uribe** · Working paper · 24 December 2026

[Paper](paper/Inventory-Gaps.pdf) · [Proofs and source](paper/main.tex) · [Bibliography](paper/references.bib) · [Data provenance](RAILWAY-REPLAY.md) · [Citation](CITATION.cff)

An operator who stores only some inventory readings may miss a peak, a later trough, or both. These tools give an exact decline interval when the transition limits and readings are known. They also allocate reporting times under a worst-case error tolerance, or choose the fewest readings to keep after the full trace is available.

For a clock with eight transitions and caps of one unit in either direction, observations at ticks 0, 7 and 8 can miss a decline of at most three units. Observing at ticks 0, 4 and 8 can miss four. The guarantee concerns the modeled grid, including its directional caps.

On the two T12 reporting halves, the exact retrospective selector used 21.2% and 15.5% fewer reports than nearest equal-time sampling to certify the same per-block limits. The railway inputs are measured normalized rates and timestamps. Stock, demand, capacity and report timing are modeled. This is a finite-trace audit, with no observation of unserved demand.

## Run the checks

Use Python 3.12 or newer with assertions enabled. All default tests are offline and use the standard library.

```sh
sh test.sh
```

For source retrieval, exact input hashes, units and baselines, see [RAILWAY-REPLAY.md](RAILWAY-REPLAY.md). With both raw data files in a separate, absolute input directory, verify the replay using the two independent selectors.

```sh
python3 -B railway_dropout.py /absolute/inputs | cmp - railway_dropout.json
sh test.sh /absolute/inputs
```

The original measurements are available from the cited public deposit and are not bundled. The Cambridge inventory archive was unavailable for a fresh replay.

The paper builds using a standard LaTeX and BibTeX environment with `sh paper/build.sh`. The script emits `paper/main.pdf`. [MIT](LICENSE) applies to the original code only. The manuscript, data sources and results carry separate terms.
