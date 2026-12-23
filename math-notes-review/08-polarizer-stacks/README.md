# Polarizer stack calculations

This is an offline calculation of normalized optical power under specified angular error models. The four core tables are model calculations. A separate reanalysis uses a published 21-point laboratory sweep. No new hardware measurements were made.

## Reproduce the four core tables

Use Python 3.10 or later in this directory. No additional packages or random seeds are needed.

```sh
python3 -B stacks.py --check -v
```

This runs six tests and compares all four tables with fresh calculations. Use `python3 -B stacks.py --write-csv` to regenerate them. With neither flag, the script runs only the tests. Values use standard double precision and the CSV files keep 11 significant figures, or 10 for vectors of angles. The checker first compares the bytes and tolerates tiny numerical differences between platforms, using relative tolerance $10^{-10}$ ($10^{-9}$ for gap vectors) and absolute tolerance $2\times10^{-12}$.

| File | Rows | Scope |
|---|---:|---|
| `grid.csv` | 2,170 | 45° and 90° rotations, seven aligned power factors, five uniform tolerance levels, 2 through 32 gaps |
| `optima.csv` | 70 | Best number of gaps on the grid and an extended search over all integers $n\ge2$ |
| `heterogeneous.csv` | 24 | Six profiles of unequal tolerances, two rotations, two aligned power factors |
| `extinction.csv` | 66 | Nominal equal gaps for 90°, 11 counts, six loss and extinction scenarios, two coherent phase choices |

The grid uses aligned power factors 0.80, 0.87, 0.90, 0.95, 0.98, 0.995 and 1. The error radii are 0°, 1°, 3°, 5° and 10°. A profile lists internal axis tolerances and gap angles in propagation order, separated by spaces. Large tolerances are stress tests. Table angles are in degrees and code functions use radians unless labeled otherwise.

## Power and uncertainty

The input and analyzer axes are fixed. Power is normalized after the input polarizer and excludes any aligned loss of the final analyzer. A design with $n$ gaps adds $n-1$ plates of aligned power transmission $\eta$. The study always requires at least one added plate, including for 45°. With nominal gaps $x_i$ and internal axis errors $e_i$, the rank-one model gives

$$
P=\eta^{n-1}\prod_{i=1}^n\cos^2(x_i+e_i-e_{i-1}).
$$

The endpoints have zero error. Internal errors are centered and bounded by $\delta_i$. With $d_i=\delta_{i-1}+\delta_i$, each nominal gap must satisfy $0\le x_i<\pi/2-d_i$. The prefixes `equal_` and `opt_` identify equal spacing and the design maximizing the worst geometric mean, respectively.

| Column suffix | Interpretation |
|---|---|
| `nominal` | Power at zero angular error |
| `robust_loss` | Maximum expected negative natural log power over all centered bounded joint laws |
| `robust_geo` | Exponential of minus that loss, the smallest geometric mean over those laws |
| `min_power` | Lowest individual power over the full error box for this design |
| `iid_log`, `iid_geo`, `iid_mean` | Expected natural log power, geometric mean and arithmetic mean under independent fair signs at each tolerance radius |

The signs in the last model are identically distributed. With different radii, the errors themselves have different marginal laws. The `gain_pp` column is the improvement of the robust geometric mean in percentage points. A design improving that criterion can decrease the lowest individual power.

For each gap the convex function $-2\log\cos$ lies below the chord between the two possible angle extremes. Centering bounds the expected loss by the average of these endpoint losses. The two opposite alternating error patterns, taken with equal probability, attain every bound simultaneously. The resulting angular loss per gap is $-\log(\cos^2 x_i-\sin^2 d_i)$. The script bisects a common marginal loss until the gaps sum to the specified rotation. It uses 64 bisections and the exact equal-gap formula when all gap radii agree.

A dynamic program keeps the minimum power, conditional expected log power and conditional expected power for each current error sign. Its minimum covers the full error box because log power is concave in the error vector and has a minimum at a vertex. Independent signs allow equal weighting of the previous states when computing the two expectations. Direct enumeration at small counts tests the dynamic program and the alternating extremal law.

## Searching beyond the grid

For uniform internal radius $\delta$, set $c=-\log\eta$. The inequality $-2\log\cos u\ge u^2$ and the sum of the nominal gaps $A$ give the lower bound

$$
L_n\ge(c+4\delta^2)n+A^2/n-c-6\delta^2
$$

on the optimized expected negative log power. This uses two edge radii $\delta$ and $n-2$ interior radii $2\delta$. Once this bound is increasing and above the best observed loss, all remaining counts can be excluded. `tail_from_n` is the first excluded value and `tail_loss_lower` is its bound. The comparisons use floating-point arithmetic. With no error or loss, unit throughput is an unattained supremum for positive rotation, so `best_n` and both tail entries are blank. The grid still has a best finite entry.

For example, at 90° and $\eta=0.98$, the preferred count falls from 11 gaps with exact alignment to seven at 5°. At $\eta=1$ and 1° it takes 45 gaps to maximize the robust geometric mean. A hard cutoff at 32 would miss that optimum. The ideal angular calculation and nominal loss model overlap [Sahu, Nain and Singh, Section III](https://doi.org/10.1119/10.0000297). Their normalization includes the aligned loss of the final analyzer, which leaves the optimal count unchanged.

## Finite extinction

For this separate calculation the input is a unit field aligned with the first axis. Each added plate in its local frame acts by $\sqrt{\eta}\,\mathrm{diag}(1,\pm1/\sqrt{R})$, where $R$ is the extinction ratio in power. The two signs represent relative phase zero and $\pi$. A final ideal analyzer selects its transmitted component. The tests compare local-coordinate propagation with direct products of rotated matrices in the laboratory frame. These two phase choices illustrate sensitivity. They do not establish a range for arbitrary phase, partial coherence, multiple reflections or simultaneous angle errors.

The [Edmund Optics 25 mm wire grid polarizer, stock 12-649](https://www.edmundoptics.com/p/25mm-dia-protective-overcoat-wire-grid-polarizer/42840/) lists 87% transmission, a transmission tolerance of ±2.5% at 420–700 nm, alignment tolerance ±1° and extinction ratio 885 at 550 nm. The model uses 0.87 as an illustrative aligned power factor and offsets it by 0.025 for two sensitivity cases. These assumptions and the two relative phases are illustrative. The alignment specification gives a scale for an error radius and supplies no probability distribution. For context on measuring leakage and retardance see [del Hoyo et al. (2025)](https://doi.org/10.1016/j.measurement.2025.118190).

## Additional checks

```sh
python3 -B floor.py --check -v
python3 -B rigorous.py --check -v
python3 -B means.py --check
python3 -B sweep.py --check
```

- [FLOOR.md](FLOOR.md) proves when two alternating configurations suffice for the minimum over assemblies. [floor.csv](floor.csv) compares both objectives in 34 cases.
- [RIGOROUS.md](RIGOROUS.md) documents the independent integer interval calculation in [rigorous.csv](rigorous.csv). The bounds cover the stated ideal model.
- [means.csv](means.csv) gives 72 sensitivity calculations. The designs are held at their centered geometric optimum. The seven- and eleven-gap cases have 5° radii and 0.98 transmission. The six-gap case has radii of 20°, 20°, 2°, 2° and 2° in propagation order, with 0.995 transmission. Each mean is the indicated fraction of its radius times a sign. The four patterns are all positive, alternating starting positive, alternating starting negative and first positive with all others zero.
- [SWEEP.md](SWEEP.md) explains the measured source, the two rows of cross-products, the three fitted responses and the optional transcription check.

[Working paper](main.pdf) · [LaTeX](main.tex) · [Literature comparison](../PRIOR-WORK-4.md) · [Collection verification](../verify-fourth.py)
