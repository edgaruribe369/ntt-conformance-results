# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Single-process rounding-kernel timing, separate from modeling and LP solve."""
from fractions import Fraction
from statistics import median
from time import process_time_ns
from controls import stream_heap
from rounding import top_counts


def timing(method, levels, demand, repeats):
    times = []
    for _ in range(3):
        begin = process_time_ns()
        for _ in range(repeats):
            method(levels, demand)
        times.append((process_time_ns() - begin) / repeats / 1000)
    return median(times)


def main():
    print("routes,demand,waterfill_us,unit_heap_us,waterfill_repetitions,heap_repetitions")
    for count in (4, 16, 64):
        for demand in (20, 2_000, 200_000):
            levels = tuple(Fraction(demand * (route + 1), count * (count + 1) // 2)
                           for route in range(count))
            assert tuple(stream_heap(levels, demand)) == top_counts(levels, demand)
            repeats_heap = max(1, 10_000 // demand)
            first = timing(top_counts, levels, demand, 400)
            second = timing(stream_heap, levels, demand, repeats_heap)
            print(f"{count},{demand},{first:.3f},{second:.3f},400,{repeats_heap}")


if __name__ == "__main__":
    main()
