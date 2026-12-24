# Prior work for the combined checkpoint paper

23 December 2026 · [Manuscript](main.pdf) · [Separate proof and implementation review](AUDIT.md)

[Anthropic Note 162](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md) motivated the question of buying time with replay. Its simulation theorem is distinct from these scheduling results. The [earlier probability review](../PRIOR-WORK-5.md) and [critical-scale review](../PRIOR-WORK-6.md) remain part of the record. We made the following additional comparisons for this edition.

## First pass — what is already optimized?

Searches paired checkpoint placement with bounded faults, real-time deadlines, adaptive rollback, fixed-duration reservations, charged attempts, multi-level recovery and partial completion.

- [Bettati, Bowen and Chung, 1992](https://people.engr.tamu.edu/bettati/Papers/rtss92.pdf) study interval selection in an imprecise computation model. We corrected the earlier conference label to the workshop listed on the first page.
- [Zhang and Chakrabarty, 2004](https://past.date-conference.com/proceedings-archive/2004/DATE04/PDFFILES/09B_3.PDF) already consider the checkpoint itself in the exposure interval. Their fixed-spacing calculation explains the leading square-root tradeoff. Prior adaptive strategies are discussed in the paper.
- [Benoit et al., 2024](https://conferences.computer.org/sc-wpub/pdfs/SC-W2024-6oZmigAQfgJ1GhPL0yE3pS/555400a508/555400a508.pdf) optimize expected work in a finite reservation. Our inverse integer problem instead fixes the allowed number of interruptions and counts every started write. We distinguish a fixed total deadline from fixed slack beyond a variable target.
- [Benoit et al., RR-8930](https://icl.utk.edu/files/publications/2017/icl-utk-956-2017.pdf) already model levels with distinct recovery and write costs. Our menu assumes equivalent fault coverage, with only the last successful layout retained and the prior layout used for a failed replacement.

## Second pass — could adjacent mathematics already give the result?

Searches paired minimax write quotas with worst-case single-fault schedules, decreasing intervals, capacity indexed by slack, rank completion in storage, erasure recovery I/O, Monge arrays and row minima. The [additional search on inverse computation](AUDIT.md#additional-literature-check-on-the-inverse-computation) was conducted separately.

- [Khan et al., FAST 2012](https://web.eecs.utk.edu/~jplank/plank/papers/FAST-2012.pdf) study recovery reads and erasure-coded storage. We treat the binary full-rank criterion and XOR redundancy as standard. They address reconstruction of stored bytes. Key authorization and manifest availability need their own timing assumptions.
- [Erickson's notes on Monge arrays](https://jeffe.cs.illinois.edu/teaching/comptop/2020/notes/15-shortest-paths.html) cover the monotonicity of row minima. Separability gives the rank bound directly. The step requiring proof is simultaneous feasibility of each positive integer segment after cost minimization. The manuscript gives a sufficient spread condition and a case in which removing it overstates capacity.
- The [PyCA AESGCM API](https://cryptography.io/en/latest/hazmat/primitives/aead/) and [Python file synchronization interface](https://docs.python.org/3/library/os.html#os.fsync) document existing operations. Local measurements use these as engineering components. They do not validate an encryption design or storage service.

The two passes did not identify an identical statement of the layout capacity theorem or the same critical curve in the material examined. Neither result carries a priority claim. The observed timing comparison is exploratory. In particular the extra per-row charge that demonstrates a strict layout switch was selected after an initial sweep.
