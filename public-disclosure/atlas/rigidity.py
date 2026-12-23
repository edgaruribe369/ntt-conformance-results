# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Finite certificates for uniqueness of the two-release neighbor mixture.

Fix the first center at zero by translation. Rows are words of weight r-1 or r.
Columns are candidate second centers of weight one or two. A one indicates a
miss, so the second center is farther than r from the row word. A nonzero
square minor modulo 101 proves full column rank over the reals. Together
with the exact uniform solution this certifies uniqueness on these columns.
The restriction to these columns needs the separate weighted-overlap result.
"""
from fractions import Fraction
import json
from math import comb


PRIME = 101


def minor(rows):
    """Return selected word masks in pivot order and their minor determinant.

    Input rows and columns are initially in ascending integer-mask order.
    Each pivot is the first remaining nonzero in the current column. On the
    selected rows in the reported order, elimination only adds multiples of
    earlier rows to later rows, preserving the determinant.
    """
    pending = [(word, row.copy()) for word, row in rows]
    chosen = []
    determinant = 1
    for col in range(len(rows[0][1])):
        idx = next((i for i, (_, row) in enumerate(pending) if row[col]), None)
        if idx is None:
            raise ArithmeticError(f"No pivot modulo {PRIME} in column {col}")
        word, pivot = pending.pop(idx)
        chosen.append(word)
        determinant = determinant * pivot[col] % PRIME
        inverse = pow(pivot[col], -1, PRIME)
        for _, row in pending:
            if row[col]:
                factor = row[col] * inverse % PRIME
                for j in range(col, len(row)):
                    row[j] = (row[j] - factor * pivot[j]) % PRIME
    return chosen, determinant


def check(b, r):
    if not 2 <= r <= b - 2:
        raise ValueError("Expected 2 <= r <= b-2")
    centers = [y for y in range(1 << b) if y.bit_count() in (1, 2)]
    rows = [(x, [int((x ^ y).bit_count() > r) for y in centers])
            for x in range(1 << b) if x.bit_count() in (r-1, r)]
    if len(rows) != comb(b+1, r) or len(centers) != comb(b+1, 2):
        raise ArithmeticError("Unexpected matrix shape")
    alpha = Fraction((b-r)*(b-r+1), b*(b+1))
    if any(Fraction(sum(row), len(centers)) != alpha for _, row in rows):
        raise ArithmeticError("Uniform mixture fails a boundary equation")
    chosen, det = minor(rows)
    if not det or len(set(chosen)) != len(centers):
        raise ArithmeticError("Missing full-rank certificate")
    return dict(b=b, r=r, rows=len(rows), columns=len(centers),
                misses_per_row=sum(rows[0][1]), alpha=str(alpha),
                rank_mod_prime=len(chosen), determinant_mod_prime=det,
                minor_row_masks=chosen)


def run():
    cases = [check(b, r) for b in range(4, 13) for r in range(2, b-1)]
    return dict(prime=PRIME, case_count=len(cases),
                rows_checked=sum(c["rows"] for c in cases),
                entries_checked=sum(c["rows"]*c["columns"] for c in cases),
                columns="Ascending integer masks of Hamming weight 1 or 2",
                minor="Use all columns and the listed row masks in order",
                cases=cases)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
