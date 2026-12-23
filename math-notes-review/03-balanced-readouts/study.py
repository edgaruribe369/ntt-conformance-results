"""Offline engineering examples for balanced two-read catalogs. Python 3.10+.

python3 -B study.py --write-csv    regenerate all three CSV files
python3 -B study.py --check        rerun tests and compare against saved CSV files

Source inputs: Texas Instruments ADS126x, revision C, Table 8-1, Sinc4,
PGA gain 32, 25 C, 5 V/0 V rails and 2.5 V reference. Rates are in samples
per second and noise values are input-referred RMS nV for a single read.
Everything else is a model calculation, not a device measurement.

The peak assumes up to 25 mV per active axis and no extra common offset.
Nominal range is not a guarantee of usable absolute input headroom. Scan times
omit settling, switching and transport. Rows outside nominal range are retained
as arithmetic examples only. Four repeats of one oriented pair have independent
random errors and the same differential bias. No sign reversal is modeled.
"""
import argparse
import csv
from fractions import Fraction as Q
from io import StringIO
from itertools import product
from math import gcd, sqrt
from pathlib import Path
import unittest

NOISE_NV = {2.5: 7, 5: 8, 10: 13, 16.6: 16, 20: 17, 50: 28, 60: 31,
            100: 41, 400: 81}
FULL_SCALE_MV = 2500 / 32
K = 12


def rms_nv(s, sigma, rho=0, bias=0, repeats=1):
    """RMS of error, including a fixed input-referred slot difference in nV."""
    if s < 1 or sigma < 0 or not -1 <= rho <= 1 or repeats < 1:
        raise ValueError("invalid noise parameters")
    return sqrt(s * sigma**2 * (1 - rho) / (2 * repeats) + s * bias**2 / 4)


def converter():
    for s in range(1, K + 1):
        blocks = K // gcd(K, s)
        n = blocks * 2**s
        peak = 25 * sqrt(s)
        for rate, sigma in NOISE_NV.items():
            yield dict(k=K, s=s, rate_sps=rate, read_rms_nV=sigma, blocks=blocks,
                       rows=n, pairs_per_target=n*s//(2*K), ideal_scan_s=n/rate,
                       nominal_peak_mV=peak, nominal_limit_mV=FULL_SCALE_MV,
                       nominal_margin_mV=FULL_SCALE_MV - peak,
                       within_nominal_range=int(peak <= FULL_SCALE_MV),
                       pair_rms_nV=rms_nv(s, sigma),
                       pair_rms_bias20_nV=rms_nv(s, sigma, bias=20))


def scenarios():
    rate, sigma = 20, NOISE_NV[20]
    for s, rho, b in product((1, 2, 3, 4, 6, 8, 12), (-0.5, 0, 0.5, 0.9),
                              (0, 10, 20, 50)):
        one = rms_nv(s, sigma, rho, b)
        four = rms_nv(s, sigma, rho, b, repeats=4)
        yield dict(k=K, s=s, rate_sps=rate, read_rms_nV=sigma, rho=rho,
                   slot_bias_nV=b, fixed_error_magnitude_nV=sqrt(s)*b/2,
                   one_pair_rms_nV=one, four_pair_rms_nV=four,
                   one_over_four_ratio=one/four,
                   within_nominal_range=int(25 * sqrt(s) <= FULL_SCALE_MV))


def stability():
    """Loss decomposition for a translated sign cube. All identities are exact."""
    for t in range(21):
        h = Q(t, 20)
        D = 4 + 2*h + h*h
        excess = D/4 - 1
        unused, midpoint, separation = 2*h/D, h*h/D, 4/D + D/4 - 2
        yield dict(h=f"{t/20:.2f}", h_exact=h, normalization_squared=D,
                   mean_gain=D/2, normalized_excess=excess, unused=unused,
                   midpoint=midpoint, separation=separation,
                   residual=excess-unused-midpoint-separation,
                   excess_decimal=float(excess), unused_decimal=float(unused),
                   midpoint_decimal=float(midpoint), separation_decimal=float(separation))


class StudyTests(unittest.TestCase):
    def test_catalog_sizes_and_scan(self):
        rows = list(converter())
        self.assertEqual(len(rows), 108)
        self.assertEqual(len({(r["s"], r["rate_sps"]) for r in rows}), 108)
        self.assertEqual(sum(r["within_nominal_range"] for r in rows), 81)
        for row in rows:
            s = row["s"]
            self.assertEqual(row["rows"]*s, 2*K*row["pairs_per_target"])
            self.assertEqual(row["within_nominal_range"], s <= 9)
        target = next(r for r in rows if r["s"] == 4 and r["rate_sps"] == 20)
        self.assertEqual((target["rows"], target["pairs_per_target"]), (48, 8))
        self.assertEqual(target["ideal_scan_s"], 2.4)
        self.assertEqual(target["nominal_peak_mV"], 50)
        self.assertAlmostEqual(target["pair_rms_bias20_nV"]**2, 2*17**2 + 20**2)

    def test_correlated_difference_and_repeats(self):
        rows = list(scenarios())
        self.assertEqual(len(rows), 112)
        for r in rows:
            s, sigma, b = r["s"], r["read_rms_nV"], r["slot_bias_nV"]
            variance = 2*sigma**2 - 2*r["rho"]*sigma**2
            for col, n in (("one_pair_rms_nV", 1), ("four_pair_rms_nV", 4)):
                self.assertAlmostEqual(r[col]**2, s/4 * (variance/n + b**2))
            if b == 0:
                self.assertAlmostEqual(r["one_over_four_ratio"], 2)
            else:
                self.assertTrue(1 < r["one_over_four_ratio"] < 2)
        self.assertEqual(rms_nv(4, 17, rho=1, bias=20, repeats=4), 20)
        self.assertEqual(rms_nv(4, 17, rho=-1), 34)

    def test_exact_translation(self):
        # Store rows as numerators over sqrt(D). Flip one original sign,
        # keeping the translation the same for both readings.
        cases = list(stability())
        self.assertEqual(len(cases), 21)
        for r in cases:
            h, D = r["h_exact"], r["normalization_squared"]
            energy = mid = sep = gain = Q(0)
            for signs in product((-1, 1), repeat=4):
                x = (signs[0] + h,) + signs[1:]
                norm2 = sum(a*a for a in x) / D
                self.assertLessEqual(norm2, 1)
                energy += norm2/16
                for i in range(4):
                    y = tuple(a - 2*signs[i]*(j == i) for j, a in enumerate(x))
                    step = x[i] - y[i]
                    self.assertEqual(step, 2*signs[i])
                    self.assertTrue(all(x[j] == y[j] for j in range(4) if j != i))
                    # Average over 16 rows and 4 requested coordinates.
                    mid += 4*((x[i]+y[i])/Q(2))**2 / D / 64
                    z = step**2 / D
                    sep += (z + 1/z - 2)/64
                    gain += 2/z/64
            self.assertEqual(1-energy, r["unused"])
            self.assertEqual(mid, r["midpoint"])
            self.assertEqual(sep, r["separation"])
            self.assertEqual(gain, r["mean_gain"])
            self.assertEqual(gain/2 - 1, r["normalized_excess"])
            self.assertEqual(r["residual"], 0)
        self.assertEqual(cases[0]["normalized_excess"], 0)
        self.assertEqual(cases[-1]["normalized_excess"], Q(3, 4))


def render(rows):
    records = list(rows)
    stream = StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    for r in records:
        writer.writerow({k: format(v, ".12g") if isinstance(v, float) else v
                         for k, v in r.items()})
    return stream.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write-csv", "--regenerate", action="store_true")
    mode.add_argument("--check", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()
    cases = unittest.defaultTestLoader.loadTestsFromTestCase(StudyTests)
    if not unittest.TextTestRunner(verbosity=2 if args.verbose else 1).run(cases).wasSuccessful():
        raise SystemExit(1)
    if args.write_csv or args.check:
        for generate in (converter, scenarios, stability):
            path = Path(__file__).with_name(generate.__name__ + ".csv")
            data = render(generate())
            if args.write_csv:
                path.write_bytes(data.encode("utf-8"))
            elif not path.is_file() or path.read_text(encoding="utf-8") != data:
                raise SystemExit(f"{path.name} missing or differs from recomputed data")
            print("wrote" if args.write_csv else "checked", path.name,
                  len(data.splitlines()) - 1, "cases")
