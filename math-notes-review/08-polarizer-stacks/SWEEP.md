# Reproducing the angular response fits

The observations are from Eduardo Andrés Bonilla Romero, Omar Montoya Trejo and Emmanuel Kinich Sandoval García, [*Práctica 5. Polarización y la Ley de Malus*](https://es.scribd.com/document/421528608/Practica-5-Polarizacion-y-Ley-de-Malus), Facultad de Ciencias, Universidad Nacional Autónoma de México, 19 March 2019. See Experiment 6 and Figure 11 for the setup, **Table 5 on pp. 16–17** for the measurements, and Figure 6 for the authors' fit. The viewer displayed the report on 23 December 2026. It is a student report hosted by a third party. Its rights notice reserves all rights. This repository includes derived cross-products and fitted coefficients only.

The experiment uses fixed crossed outer axes, a rotating middle plate, white lamp light and a detector reporting power in microwatts. The reported angular uncertainty is ±0.5°. The regression fixes the ideal 90° period. It estimates the peak location, without identifying individual plate losses or testing a count optimum. The ordinary fit gives a negative floor. The zero-floor alternative checks how strongly the fitted peak depends on that physically questionable result.

## Offline check

Run `python3 -B sweep.py --check` here. The two rows of [sweep-stats.csv](sweep-stats.csv) retain the upper triangle of the weighted Gram matrix, the three weighted cross-products with the response and its weighted sum of squares. The columns of the design matrix are 1, cosine of four times the angle, and sine of four times the angle. Weights are all one or the reciprocal of the reported power uncertainty squared. The label `c` in [sweep-fits.csv](sweep-fits.csv) denotes the sine coefficient called h in the article.

The third model fits a nonnegative multiple of one minus a shifted cosine over 90,000 trial shifts spaced 0.001° apart. The reported root mean squared errors use the same unweighted denominator of 21 in all three cases. The phase grid is only a numerical choice. The source readings cannot resolve millidegrees.

## Check the aggregate data against Table 5

To verify the transcription separately, use the crossed-axis table. Table 4 describes a different experiment. Prepare a headerless CSV with one record per angle from 0 through 200 degrees inclusive at 10-degree spacing, in ascending order. Give three numeric columns in this order.

1. Rotation angle in degrees.
2. Detector reading in microwatts.
3. Quoted power uncertainty in microwatts.

Keep all 21 rows, including any readings displayed as zero. Use decimal points. Run `python3 -B sweep.py --source /path/to/table5.csv --check` to compare both sets of cross-products to the repository copy and rerun the fits. The command with `--check` does not replace any file. Without the underlying source, pointwise residuals and transcription accuracy cannot be independently checked from these summaries alone.
