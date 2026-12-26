"""Offline placement from physical site pair counts for the phased Hamming family."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import argparse
import csv
import json
from fractions import Fraction
from itertools import combinations
from math import sqrt, log

CUTS = tuple(combinations(range(7), 4))
GROUPED = (0, 1, 2, 3)

def read_counts(handle):
    rows = csv.reader(handle)
    if next(rows, None) != ['i', 'j', 'count']:
        raise ValueError('expected header i,j,count')
    data = {}
    for row in rows:
        i, j, count = map(int, row)
        if not 0 <= i < j < 7 or count < 0 or (i,j) in data:
            raise ValueError('unique pairs 0 <= i < j < 7 and nonnegative counts required')
        data[i,j] = count
    if not sum(data.values()):
        raise ValueError('at least one observed double loss required')
    return data

def cross(data, cut):
    return sum(n for (i,j), n in data.items() if (i in cut) != (j in cut))

def choose(train):
    return max(CUTS, key=lambda cut: cross(train,cut))

def order(cut):
    a, b = iter([0,1,3,6]), iter([2,4,5])
    return [next(a if i in cut else b) for i in range(7)]

def report(train, test, p, cycles=None, iid=False):
    if not 0 <= p <= Fraction(1,8):
        raise ValueError('p outside phased Hamming range')
    n = sum(test.values())
    if cycles is not None and cycles < n:
        raise ValueError('total evaluation cycles below pair count')
    same = (3+sqrt(1-4*p))/4
    opp = (1+sqrt(1-2*p))/2
    # Rationalize opp - same to retain small gains.
    span = 2*float(p)**2/((2*sqrt(1-2*p)+1+sqrt(1-4*p))*(1-2*p+sqrt(1-4*p)))
    cut = choose(train)
    rate = cross(test,cut)/n
    base = cross(test,GROUPED)/n
    gain = (rate-base)*span
    out = dict(p=float(p), mean_triple_purity=.15-float(p)/10,
               one_erasure_fidelity=(1+sqrt(1-p))/2,
               chosen_code_bits_by_physical_site=order(cut),
               grouped_code_bits_by_physical_site=order(GROUPED),
               training_cross_fraction=cross(train,cut)/sum(train.values()),
               evaluation_double_losses=n, evaluation_cross_fraction=rate,
               grouped_F=same+base*span, random_layout_expected_F=same+4*span/7,
               chosen_F=same+rate*span, conditional_gain_over_grouped=gain,
               pair_ceiling=opp)
    if cycles is not None:
        out['modeled_gain_per_cycle_if_other_events_unchanged'] = gain*n/cycles
    if iid:
        margin = span*sqrt(2*log(40)/n)
        out['iid95_conditional_gain_interval'] = [max(-span,gain-margin),min(span,gain+margin)]
    return out

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('training')
    parser.add_argument('evaluation')
    parser.add_argument('--p',type=Fraction,default=Fraction(1,8))
    parser.add_argument('--cycles',type=int)
    parser.add_argument('--iid',action='store_true',help='Assume independent held-out identically distributed pair events')
    args=parser.parse_args()
    try:
        with open(args.training,newline='') as train, open(args.evaluation,newline='') as test:
            print(json.dumps(report(read_counts(train),read_counts(test),args.p,args.cycles,args.iid),indent=2))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
