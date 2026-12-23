# Two literature checks for mathematics papers 3 and 4

23 December 2026 · [All four mathematics papers](README.md) · [Literature comparison for the first nine papers](PRIOR-WORK.md)

## Selection and scope

The [screening record](selection.csv) maps 222 numbered directories to Git trees at the [original release](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes). The separate 000000 introduction is excluded. All numbered topics were screened at title level. This was a selection pass, not a verification of 222 proofs. We removed TLS, graph theory and the two mathematical subjects already covered in this series. The final choice favored problems that admit an exact calculation, an independent finite check and a measurable cost or error in an application.

For the selected notes we read the full introductory documents and the relevant TeX statements. The first literature pass examined the motivating constructions and their closest named research areas. An independent second pass searched for the proposed conclusions under different terminology. The results changed the scope of both papers. A further targeted check examined the noisy approximation formula after the one-block precedent was found. This is a selective review of indexed work, not evidence of priority.

## Paper 3 · Balanced two-read measurements

[Source statement](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000206-real-ldc-superpolynomial-length/tex/intro.tex#L11-L32) · [Cancellation example](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000206-real-ldc-superpolynomial-length/README.md) · [New paper](03-balanced-readouts/main.pdf)

### First pass — local recovery and instrumentation

Search terms included *simple real approximate LDC*, *two-query vector cancellation*, *complementary single pixel imaging*, *differential readout* and *correlated double sampling*.

- [Briët, Dvir, Hu and Saraf, §1.1](https://arxiv.org/pdf/1402.6952) already formulate difference-based recovery and the full cube example. The signed cube is an established construction.
- [Barnes, Analog Dialogue](https://www.analog.com/en/resources/analog-dialogue/articles/integrated-solutions-for-ccd-signal-processing.html) describes baseline subtraction and its dependence on noise correlation. [Scotté, Galland and Rigneault](https://arxiv.org/abs/2210.01915) explain why signal-dependent photon noise changes the comparison between modulation schemes.
- [Texas Instruments, ADS126x Rev. C, Table 8-1](https://www.ti.com/lit/ds/symlink/ads1262.pdf#page=26) supplies nine primary-converter noise values at gain 32 and Sinc4. They are scaled to nV RMS. The example assumes an external signed summing stage, illustrative 25 mV signals and ideal scan timing. No test fixture was measured.

### Second pass — competing formulations

Search terms included *one-attribute paired comparison designs*, *biased spring balance weighing*, *conditional entropy inequalities*, *complementary exposures* and *optimal variance allocation*.

- [Graßhoff et al., §3.1](https://arxiv.org/pdf/2001.09036#page=8) use binary profiles differing in one attribute. [Graczyk, Lemma 2.1 and Theorem 2.2](https://www.kybernetika.cz/content/2011/6/893/paper.pdf#page=3) considers a common intercept and trace-of-variance bounds. These studies use aggregate information.
- [Madiman and Tetali, Proposition I](https://arxiv.org/pdf/0901.0044#page=1) give the entropy inequality underlying the elementary feasibility bound. [Zhao et al., equations 7–11](https://arxiv.org/pdf/2109.02333#page=3) show a physical use of complementary exposures. Their physical patterns have a different interpretation from the signed rows here.

**Claim retained for review.** The combined setting requires every drawn pair to recover a coordinate exactly, reject a common offset, obey a per-target use limit and meet a row energy budget. The specific claims to scrutinize are the exact excess decomposition, equality and stability conditions, minimum storage at that equality and the outage count. We found no exact match for this combination. The storage result applies at the variance floor. It gives no general improvement to Note 206's adversarial coding theorem.

## Paper 4 · Shared refresh noise

[Source statement](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/tex/intro.tex#L15-L30) · [Source exposition](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/README.md) · [New paper](04-shared-noise/main.pdf)

### First pass — Fourier growth and reliability

Search terms included *read-once polynomial Fourier growth*, *noise operator weighted spectral norm*, *disjoint Boolean composition*, *logic reliability* and *probabilistic transfer matrix*.

- [Błasiok et al.](https://arxiv.org/pdf/2107.10797) study level weights and disjoint compositions. [O'Donnell, Proposition 2.47](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf) gives the independent noise multiplier.
- [Krishnaswamy et al.](https://web.eecs.umich.edu/~imarkov/pubs/conf/date05-ptm.pdf) develop probabilistic transfer matrices for logic reliability. Our two-state bypass model is a hypothetical test-harness scenario, not a measured device failure law.

### Second pass — prior extremizers and approximation

Search terms included *Boolean Bohr radius*, *third-order convex stochastic dominance*, *spectral unit ball signed parity*, *worst-case AND bias*, *uniform approximate spectral norm* and *importance sampling*.

- [Defant, Mastyło and Pérez, Theorem 2.1 and proof](https://arxiv.org/pdf/1707.09186#page=5) already give the one-block formula and cutoff. Taking products on independent coordinates is immediate.
- [Denuit, Lefèvre and Shaked, Theorem 5.2](https://files.ele-math.com/articles/mia-01-56.pdf) and [Timpanaro, Theorem 4](https://arxiv.org/pdf/2102.12352#page=15) supply the two-moment extremal principle. The paper applies it to a particular response polynomial.
- [Werner and Wolf, §III.C](https://arxiv.org/pdf/quant-ph/0102024#page=4) give the signed-parity hull geometry. [Ambainis et al., Theorem 9](https://arxiv.org/pdf/1112.2856#page=9) give the noiseless AND bias. [Chattopadhyay and Mande, §5](https://arxiv.org/pdf/1704.02537) discuss duality for approximate spectral norm. Signed Monte Carlo costs also have a precedent in [Pashayan et al.](https://arxiv.org/abs/1503.07525).

**Claim retained for review.** The paper characterizes when a particular supporting functional gives the exact uniform approximation error after a shared random refresh. It treats an additional case after Fourier signs change, supplies a constructive two-state sampler and derives an explicit threshold for variance under a robust decision. We found no exact match for the shared-law equality criterion. A large spectral cost is specific to an estimator class. The underlying one-bit probability can still be cheap to evaluate directly.

## Boundaries

The checks establish agreement of finite calculations with the supplied implementations. They do not certify the proofs, establish historical priority or replace hardware validation. Neither paper relies on the correctness of an unverified external theorem for its principal calculation. Both state their model assumptions and give self-contained derivations.
