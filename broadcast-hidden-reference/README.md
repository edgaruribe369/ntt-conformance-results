# Quantum Channel Tests with Unheralded Reference Loss

Edgar Uribe · Research preprint · 27 December 2026

[Read the paper](paper/Broadcast-Hidden-Reference.pdf) · [BibTeX](Broadcast-Hidden-Reference.bib) · [RIS](Broadcast-Hidden-Reference.ris)

The paper gives exact local information bounds for an axisymmetric channel tested with a reference that may be replaced by the maximally mixed state. When the replacement flag is hidden, the optimized SLD and BKM information coincide with the heralded SLD optimum at squared reference survival. If the entangled probe is strictly coherence-optimal, one readout can attain both of its SLD bounds exactly when the reference dimension divides the system dimension. Revealing a positive fraction of flags can change the optimal Schmidt rank for BKM information. The paper also gives a finite qutrit example where two locally tied probes switch order.

## Reproduce

Run the proofs' numerical checks with Python 3 and NumPy using `sh test.sh`. The scripts build model density matrices, verify exact formulas and compare concrete readouts. The results in `test-results.txt` are numerical checks of a model. They include no hardware measurements. Run `sh paper/build.sh` with pdfLaTeX and BibTeX to rebuild the paper. From this folder, run `sha256sum -c SHA256SUMS` to verify the distributed files.

The MIT license covers original code. See the paper's bibliography for prior work.
