# Contrast experiment design

Edgar Uribe · 22 December 2026 · Follow-up fixed after the mixed-width study and before this run

Subtracting one common column offset from all expert rows leaves top-two selection and normalized gate probabilities unchanged in exact arithmetic. Test a shared grid with an optimized per-column rounding threshold minimizing squared error after removing the mean across experts. Use 12 fresh training seeds 401 through 412, unchanged architecture, training positions and optimizer, and 16,384 predictions beginning with an independent context at offset 1,083,000. No calibration on these positions. Report all seeds. They share their text and architecture.

Compare at four and six bits. Controls are rowwise max absolute scaling, midpoint centering followed by rowwise scaling, and simple nearest rounding on the same shared unsigned grid as the optimized contrast method. The primary comparison is against rowwise scaling at six bits. Require strictly fewer top-two changes and strictly lower forward next-character KL in the median of seedwise relative changes, with at least 9 of 12 strict wins on both measures jointly. Other comparisons, including top prediction and loss, are descriptive. Report actual payload bytes, including stored scales. This is a local design without external preregistration.
