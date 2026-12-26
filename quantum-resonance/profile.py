"""Period-two arithmetic coefficient and test against direct finite sums."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import csv
import math
import numpy as np
from pathlib import Path

PI = np.pi


def smooth(c, m4):
    return 1/8 + c*c/16 + (3*c*c-1)*m4/24


def dist2(t):
    return (t+1) % 2-1


def spectrum(eta):
    # Nonzero eta used here is >= .2, so 30 harmonics suffice.
    if eta < 0.2:
        raise ValueError("use eta = 0 or eta >= .2")
    j = np.arange(1, 31)
    return -2*np.exp(-0.5*(PI*j*eta)**2)/(PI*j)**2


def row_envelope(x, eta):
    if eta == 0:
        return dist2(x)**2/2-1/3, dist2(x)
    coef = spectrum(eta)
    g = np.polynomial.Chebyshev(np.r_[0., coef])
    dg = g.deriv()
    def slope(z):
        return -PI*np.sin(PI*z)*dg(np.cos(PI*z))
    # z + g'(z) = x. The minimizer lies within one unit.
    lo, hi = x-1, x+1
    for _ in range(52):
        z = (lo+hi)/2
        mask = z+slope(z) < x
        lo, hi = np.where(mask, z, lo), np.where(mask, hi, z)
    return g(np.cos(PI*z))+(x-z)**2/2, x-z


class Phase:
    def __init__(self, beta, eta, mixed=False, size=16384):
        self.x = np.arange(size)*(2/size)
        L, slope = row_envelope(self.x, eta)
        m = np.arange(size//2+1)
        self.coeff = np.exp(-0.5*(PI*beta*m)**2)
        if mixed:
            self.coeff[1::2] = 0.
        self.P = np.fft.irfft(np.fft.rfft(L)*self.coeff,n=size)
        smoothed = np.fft.irfft(np.fft.rfft(slope)*self.coeff,n=size)
        self.mean = -0.5*np.mean(slope*slope-smoothed*smoothed)

    def __call__(self, point):
        return float(np.max(self.P-0.5*dist2(self.x-point)**2))


def predict(size, data):
    out = []
    for label, d, sigma, detune, mixed in [
        ("2",math.sqrt(.4),.6,0.,True),
        ("3",1/math.sqrt(5),.8,0.,False),
        ("sqrt2",0.,1/3,0.,False),
        ("3+1/sqrt(n)",1/math.sqrt(5),.8,.1,False),
        ("3+4/sqrt(n)",1/math.sqrt(5),.8,.4,False)
    ]:
        value = smooth(1.,1+sigma*sigma)
        if d:
            cell = Phase(sigma/(4*d),detune/d,mixed,size)
        for row in data:
            if row['ratio'] != label:
                continue
            n = int(row['n'])
            assert float(row['c']) == 1.
            pred = value
            if d:
                pred += d*d*cell(math.sqrt(n)/(2*d) - n%2)
            measured = float(row['scaled'])
            out.append((label,n,measured,pred,measured-pred))
    return out


def check():
    with Path('sums.csv').open() as f:
        data = list(csv.DictReader(f))
    fine, coarse = (predict(N,data) for N in [32768,8192])
    assert len(fine) == len(coarse) == 30
    gap = max(abs(a[3]-b[3]) for a,b in zip(fine,coarse))
    assert gap < 2e-6
    print('grid change',gap)
    for label in dict.fromkeys(a[0] for a in fine):
        vals = [row for row in fine if row[0]==label]
        print(label, 'maximum residual by adjacent pair',
              [max(abs(r[-1]) for r in vals[j:j+2]) for j in range(0,6,2)])
    for eta in [0,.25,.6]:
        for mixed in [False,True]:
            cell = Phase(.31,eta,mixed,4096)
            integral = np.mean([cell(u) for u in cell.x[::4]])
            assert abs(integral-cell.mean) < 2e-6
    print('six phase-mean checks passed')
    with Path('predictions.csv').open('w') as f:
        print("ratio,n,finite_scaled,asymptotic_scaled,residual",file=f)
        for label,n,a,b,e in fine:
            print(f"{label},{n},{a:.10f},{b:.10f},{e:.10f}",file=f)


if __name__ == '__main__':
    check()
