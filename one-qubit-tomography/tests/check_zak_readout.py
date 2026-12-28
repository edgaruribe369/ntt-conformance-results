"""Reproduce the orthogonal Zak-window projective readout."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import comb, isqrt

import numpy as np

def smootherstep(t):
    t = np.clip(t, 0, 1)
    return t**3 * (10 + t * (-15 + 6*t))


@lru_cache(maxsize=None)
def zak_window(side):
    x = (np.arange(side) + 0.25)[:, None] / side
    y = np.arange(side)[None, :] / side
    blend = smootherstep(2*x - 0.5)
    phase = (1 - blend) * smootherstep(y/x**2) + blend*y
    grid = np.exp(2j*np.pi*phase)
    return (np.fft.ifft(grid, axis=1).T / np.sqrt(side)).ravel()


def exact_spread(side, offset, weight):
    length = side**2
    delta = np.arange(length)
    wraps = (delta + offset) // side
    return float(weight @ ((side - wraps)*delta**2 + wraps*(length - delta)**2) / side)


@lru_cache(maxsize=None)
def window_packets(side):
    window = zak_window(side)
    weight = abs(window)**2
    offset = min(range(side), key=lambda offset: exact_spread(side, offset, weight))
    return np.stack([np.roll(window, offset + a*side) for a in range(side)])


@lru_cache(maxsize=None)
def four_squares(size):
    if size == 0:
        return ()
    for outer in range(isqrt(size), -1, -1):
        r1 = size - outer**2
        for middle in range(isqrt(r1), -1, -1):
            r2 = r1 - middle**2
            for inner in range(isqrt(r2), -1, -1):
                last = isqrt(r2 - inner**2)
                if last**2 == r2 - inner**2:
                    return tuple(side for side in (outer, middle, inner, last) if side)
    raise AssertionError("four-square representation missing")


def shell_blocks(size):
    midpoint = (size + 1) // 2
    for start, stop, direction in ((0, midpoint, 1), (midpoint, size, -1)):
        a = 1
        remaining = stop - start
        while a <= remaining:
            width = min(a, remaining - a + 1)
            side = max(1, int(a**0.4))
            count, residue = divmod(width, side**2)
            sides = (side,)*count + four_squares(residue)
            first = start + a - 1 if direction == 1 else stop - a
            for block_side in sides:
                block_size = block_side**2
                low = first if direction == 1 else first - block_size + 1
                yield low, block_side
                first += direction * block_size
            a *= 2


def spin_fisher(size):
    j = (size - 1) / 2
    magnetic_weights = np.arange(size) - j
    ladder = np.sqrt((j - magnetic_weights)*(j + magnetic_weights + 1))
    measured = 0.0
    for low, side in shell_blocks(size):
        high = low + side**2
        packets = window_packets(side)
        z = abs(packets)**2 @ magnetic_weights[low:high]
        plus = (packets[:, 1:].conj()*packets[:, :-1]) @ ladder[low:high - 1]
        measured += side*np.sum(z*z + abs(plus)**2)
    return 4*measured/size


def dense_spin_fisher(size):
    j = (size - 1) / 2
    weights = np.arange(size) - j
    ladder = np.sqrt((j - weights)*(j + weights + 1))
    basis = np.zeros((size, size), dtype=complex)
    for low, side in shell_blocks(size):
        high = low + side**2
        positions = np.arange(side**2)
        packets = window_packets(side)
        modulations = np.exp(2j*np.pi*np.arange(side)[:, None]*positions/side)
        block = (packets[:, None, :] * modulations[None, :, :]).reshape(side**2, side**2)
        basis[low:high, low:high] = block.T
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(size), atol=2e-12)
    jz = np.diag(weights)
    plus = np.diag(ladder[:-1], -1)
    scores = (2*jz, plus + plus.conj().T, (plus - plus.conj().T)/1j)
    return sum(np.square(abs(np.diag(basis.conj().T @ score @ basis))).sum()
               for score in scores)/size


def validate_window(side, dense=False):
    length = side**2
    delta = np.arange(length)
    window = zak_window(side)
    weight = abs(window)**2
    np.testing.assert_allclose(np.sum(weight), 1, atol=1e-13)
    circular = np.minimum(delta, length - delta)
    expected_square = weight @ (circular * (length - circular))
    shift_error = np.sum(abs(np.roll(window, 1) - window)**2)
    average = np.mean([exact_spread(side, t, weight) for t in range(side)])
    np.testing.assert_allclose(average, expected_square, atol=1e-12, rtol=1e-13)
    if dense:
        packets = window_packets(side)
        modulations = np.exp(2j*np.pi*np.arange(side)[:, None]*delta/side)
        basis = (packets[:, None, :] * modulations[None, :, :]).reshape(length, length)
        np.testing.assert_allclose(basis.conj() @ basis.T, np.eye(length), atol=2e-12)
    return shift_error*length, float(weight @ circular)/side


def aggregate(n):
    result = 0.0
    for k in range(n//2 + 1):
        size = n - 2*k + 1
        multiplicity = comb(n, k) - (comb(n, k - 1) if k else 0)
        result += (size*multiplicity/2**n)*spin_fisher(size)
    return result


def main():
    for side in range(1, 13):
        validate_window(side, dense=True)
    for size in range(1, 84):
        np.testing.assert_allclose(spin_fisher(size), dense_spin_fisher(size), atol=1e-10)
    print("12 dense Gabor orthogonality and 83 dense spin Fisher checks passed.")
    for side in (8, 16, 32, 64, 128):
        shift, position = validate_window(side)
        print(f"Zak side {side:3}: scaled shift error {shift:.7f}, scaled circular first moment {position:.7f}.")
    for size in (65, 129, 257, 513, 1025, 2049, 4097):
        j = (size - 1)/2
        error = 4*j*(j + 1) - spin_fisher(size)
        print(f"Spin j={j:4.0f}: deficit {error:.6f}, scaled by j^(6/5) {error/j**1.2:.8f}.")
    for n in (32, 128, 512, 1024):
        fisher = aggregate(n)
        print(f"Copies n={n:4}: Fisher fraction {fisher/(3*n):.8f}; deficit {(3*n - fisher):.6f}.")


if __name__ == "__main__":
    main()
