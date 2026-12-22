# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Eight larger synthetic routers. Report all outcomes, including infeasibility."""
import json
import router as r
import study


def scale():
    records = []
    for seed in range(42000, 42008):
        c = study.generate(seed, 256, 128, 8)
        record = dict(seed=seed, radius_units=int((c["box"][0][1]-1)*r.S))
        for label, table in (("menu", study.menu(c)), ("hull", r._tables(c)[3])):
            if r._passes(table, [16]*256):
                plan = study.analyze(c, table, exhaustive=False)
                record[label] = {key: value for key, value in plan.items() if key != "bits"}
                record[label]["width_counts"] = [plan["bits"].count(b) for b in r.BITS]
                if len(r.pack(c, plan["bits"])) != plan["payload"]:
                    raise ArithmeticError("wrong payload length")
            else:
                record[label] = None
        records.append(record)
        r._build.cache_clear()
    return records


if __name__ == "__main__":
    print(json.dumps(scale(), indent=2))
