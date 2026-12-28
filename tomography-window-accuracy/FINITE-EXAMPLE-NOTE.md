# Finite-example chart convention

Edgar Uribe · 28 December 2026

The finite values in Table 1 of [A Sharp Accuracy Law for Compact Quantum Tomography Windows](paper/Tomography-Window-Accuracy.pdf) are reproduced by [the archived validator](tests/check_profile_accuracy.py). It uses the centered polar chart

\[
u(m)=\beta\sqrt{j+1}\arcsin\!\left(\frac{m}{j+1}\right).
\]

Section 3.1 displays the same chart translated to put the lower endpoint at zero. The translation changes the alignment with the integer window centers and can change the finite values. The resolution of identity, outcome count and limiting accuracy law hold with either chart. Use the centered chart for the reported finite examples.
