# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Measured-rate-inspired inventory cases with hypothetical routes and receipts."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from dataclasses import asdict, dataclass, replace
from decimal import Decimal
from hashlib import md5, sha256
from itertools import product
import json
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"
CHEN_HASH = "283e50cc39b39909778b3e11b9ecc574e3d2d133dbc613630df6808d8a54055a"
IRELAND_HASHES = {
    "baseline": "969f308788e6181380523f2931d952cd",
    "continuous_noisy": "5c3edcff522f0df8c8d96f46e8c18780",
}
ATTENUATIONS = ("9.0", "12.0", "15.0")
EPOCHS = 3
EPOCH_LENGTH = 3


@dataclass(frozen=True)
class Case:
    case_id: str
    source: str
    topology: str
    links: tuple[tuple[str, str], ...]
    routes: tuple[tuple[int, ...], ...]
    masks: tuple[int, ...]
    demands: tuple[int, ...]
    receipts: tuple[tuple[tuple[int, ...], ...], ...]
    initial: tuple[int, ...]
    capacities: tuple[int, ...]
    rate_labels: tuple[str, ...]
    load_percent: int
    fixed_policy: tuple[tuple[int, ...], ...] | None = None

    def observations(self, lag: int) -> tuple[tuple[tuple, ...], ...]:
        """Receipt history visible under a fixed reporting delay in model slots."""
        if lag < 0:
            raise ValueError("lag must be nonnegative")
        return tuple(
            tuple(path[:max(0, t + 1 - lag)] for t in range(len(self.demands)))
            for path in self.receipts
        )

    @property
    def per_path_demands(self) -> tuple[tuple[int, ...], ...]:
        return (self.demands,) * len(self.receipts)


def read_data():
    chen_bytes = (DATA / "chen-monthly.csv").read_bytes()
    if sha256(chen_bytes).hexdigest() != CHEN_HASH:
        raise ValueError("Chen snapshot checksum mismatch")
    reader = csv.DictReader(chen_bytes.decode("ascii").splitlines())
    labels = tuple(reader.fieldnames[1:])
    rows = tuple(reader)
    if tuple(int(row["month"]) for row in rows) != tuple(range(1, 32)):
        raise ValueError("Chen dates changed")
    chen = tuple(tuple(int(Decimal(row[label]) // 5) for label in labels) for row in rows)
    ireland = {}
    for condition, checksum in IRELAND_HASHES.items():
        content = (DATA / f"{condition}.csv").read_bytes()
        original = content.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        if md5(original).hexdigest() != checksum:
            raise ValueError(f"IrelandQCI {condition} checksum mismatch")
        grouped = defaultdict(list)
        for row in csv.DictReader(content.decode("ascii").splitlines()):
            if row["Condition"] != condition or row["System"] != "Toshiba_LE_Research":
                raise ValueError("IrelandQCI condition or device changed")
            grouped[row["VOA_dB"]].append(int(row["SecureKeyRate_bps"]) // 100_000)
        expected = 105 if condition == "baseline" else 104
        if tuple(grouped) != ATTENUATIONS or any(len(group) != expected for group in grouped.values()):
            raise ValueError("IrelandQCI attenuation groups changed")
        ireland[condition] = {label: tuple(values) for label, values in grouped.items()}
    return chen, labels, ireland


def topology(name, count):
    """Realizable hypothetical same-endpoint paths with a physical common trunk."""
    if count < 3:
        raise ValueError("at least three routes are required")
    if name == "parallel":
        vertices = [("S", "H", f"X{i}", "T") for i in range(count)]
    elif name == "group":
        vertices = [("S", "H", "G", f"X{i}", "T") for i in range(2)]
        vertices.extend(("S", "H", f"X{i}", "T") for i in range(2, count))
    elif name == "crossing":
        vertices = [("S", "H", "A", "T"), ("S", "H", "A", "B", "T"), ("S", "H", "B", "T")]
        vertices.extend(("S", "H", f"X{i}", "T") for i in range(3, count))
    else:
        raise ValueError(f"unknown topology {name!r}")
    route_links = [tuple(zip(path, path[1:])) for path in vertices]
    links = tuple(dict.fromkeys(edge for route in route_links for edge in route))
    routes = tuple(tuple(links.index(edge) for edge in route) for route in route_links)
    masks = tuple(sum(1 << i for i, route in enumerate(routes) if e in route) for e in range(len(links)))
    return links, routes, masks


def nominal_slot(receipts, masks, n_routes):
    """Static single-slot supply diagnostic for the three chosen layouts."""
    upper = [min(x for x, m in zip(receipts, masks) if m == 1 << i) for i in range(n_routes)]
    by_mask = {m: min(x for x, y in zip(receipts, masks) if y == m) for m in set(masks)}
    trunk = by_mask[(1 << n_routes) - 1]
    if 0b110 in by_mask:
        a, b = by_mask[0b011], by_mask[0b110]
        branches = max(
            min(upper[0], a - x) + x + min(upper[2], b - x)
            for x in range(1 + min(a, b, upper[1]))
        ) + sum(upper[3:])
    elif 0b011 in by_mask:
        branches = min(sum(upper[:2]), by_mask[0b011]) + sum(upper[2:])
    else:
        branches = sum(upper)
    return min(trunk, branches)


def make_case(source, name, count, seed, data):
    chen, chen_labels, ireland = data
    links, routes, masks = topology(name, count)
    link_count = len(links)
    if source == "chen":
        if link_count > len(chen_labels):
            raise ValueError("need distinct Chen source columns")
        chosen = tuple((seed * 3 + j * 7) % len(chen_labels) for j in range(link_count))
        labels = tuple(chen_labels[i] for i in chosen)
    elif source == "ireland":
        labels = tuple(ATTENUATIONS[(j + seed) % len(ATTENUATIONS)] for j in range(link_count))
    else:
        raise ValueError(f"unknown source {source!r}")

    paths = []
    for choices in product(range(2), repeat=EPOCHS):
        receipts = [(0,) * link_count]
        for k, branch in enumerate(choices):
            for t in range(EPOCH_LENGTH):
                if source == "chen":
                    start = (5 * seed + 4 * k + 12 * branch) % (len(chen) - EPOCH_LENGTH + 1)
                    month = start + t
                    receipts.append(tuple(chen[month][j] for j in chosen))
                else:
                    condition = ("baseline", "continuous_noisy")[branch]
                    arrays = ireland[condition]
                    receipts.append(tuple(
                        arrays[label][(seed * 13 + k * 17 + j * 7) % (len(arrays[label]) - EPOCH_LENGTH + 1) + t]
                        for j, label in enumerate(labels)
                    ))
        paths.append(tuple(receipts))

    # Scale model loads by a same-slot supply diagnostic, before storage.
    supply_total = sum(nominal_slot(row, masks, count) for path in paths for row in path[1:])
    load_percent = (75, 100, 125)[seed % 3]
    d = max(1, supply_total * load_percent // (len(paths) * EPOCHS * EPOCH_LENGTH * 100))
    slots = 1 + EPOCHS * EPOCH_LENGTH
    if seed % 2:
        demands = tuple(d if t in (0, slots - 1) else (2 * d if t % 2 == 0 else 0) for t in range(slots))
    else:
        demands = (d,) * slots
    opening = d + (d + 1) // 2
    capacity = opening + 2 * d
    return Case(
        f"{source}-{name}-r{count}-s{seed}", source, name, links, routes, masks, demands,
        tuple(paths), (opening,) * link_count, (capacity,) * link_count, labels, load_percent,
    )


def fixed_boundary(case):
    """Compute componentwise minimum stock and capacity for one fixed split."""
    n_routes = len(case.routes)
    offset = 0
    fixed = []
    for d in case.demands:
        full_cycles, remainder = divmod(d, n_routes)
        fixed.append(tuple(full_cycles + ((i - offset) % n_routes < remainder) for i in range(n_routes)))
        offset = (offset + d) % n_routes
    usage = [
        tuple(sum(x for i, x in enumerate(split) if mask & (1 << i)) for mask in case.masks)
        for split in fixed
    ]
    stock = [0] * len(case.links)
    capacity = [0] * len(case.links)
    for path in case.receipts:
        needed = [0] * len(case.links)
        for receipts, take in zip(reversed(path), reversed(usage)):
            for e, (arrival, consumed) in enumerate(zip(receipts, take)):
                before_draw = needed[e] + consumed
                capacity[e] = max(capacity[e], before_draw)
                needed[e] = max(0, before_draw - arrival)
        stock = [max(a, b) for a, b in zip(stock, needed)]
    return replace(
        case, case_id=case.case_id + "-fixed-boundary",
        initial=tuple(stock), capacities=tuple(capacity), fixed_policy=tuple(fixed),
    )


def cases(*, include_fixed=True):
    data = read_data()
    for source, count, name, seed in product(
        ("chen", "ireland"), (3, 4, 5), ("parallel", "group", "crossing"), (0, 1, 2)
    ):
        if (source, count, name) != ("chen", 5, "group"):
            case = make_case(source, name, count, seed, data)
            yield case
            if include_fixed:
                yield fixed_boundary(case)


def summary():
    values = list(cases())
    groups = defaultdict(list)
    for c in values:
        groups[(c.source, c.topology)].append(c)
    print("source,topology,cases,fixed_boundary,routes_min,routes_max,modeled_demand_min,modeled_demand_max")
    for (source, name), group in sorted(groups.items()):
        demands = [slot for c in group for slot in c.demands]
        counts = [len(c.routes) for c in group]
        fixed = sum(c.fixed_policy is not None for c in group)
        print(f"{source},{name},{len(group)},{fixed},{min(counts)},{max(counts)},{min(demands)},{max(demands)}")
    print(f"cases={len(values)} scenarios_per_case={len(values[0].receipts)} slots={len(values[0].demands)}")
    print("inputs:", 31 * 11, "Chen monthly averages and", (105 + 104) * 3, "IrelandQCI samples")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jsonl", action="store_true", help="write full case records to stdout")
    args = parser.parse_args()
    if args.jsonl:
        for case in cases():
            print(json.dumps(asdict(case), separators=(",", ":")))
    else:
        summary()


if __name__ == "__main__":
    main()
