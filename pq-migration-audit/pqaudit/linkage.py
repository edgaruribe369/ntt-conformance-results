"""Two-hop reporting sensitivity from aggregate counts. Edgar Uribe. Python 3.10+."""
import argparse
import csv
import json
from pathlib import Path

CELLS = ("HH", "HX", "HU", "XH", "XX", "XU", "UH", "UX", "UU")


def analyze(tables, required, max_moved):
    """Bound covered requests given an integer budget of changed row assignments.

    Each 9-tuple gives a two-hop contingency table in CELLS order. A true match
    can permute second-hop assignments only within its disjoint stratum. The
    movement budget covers all supplied strata combined. Unknowns can be either
    class. These assumptions, including completeness, must be verified separately.
    """
    n = known = possible = min_joint = max_joint = 0
    for cells in tables:
        cells = tuple(cells)
        if len(cells) != 9 or any(type(x) is not int or x < 0 for x in cells):
            raise ValueError("each stratum needs nine nonnegative integer counts")
        hh, hx, hu, xh, xx, xu, uh, ux, uu = cells
        total = sum(cells)
        if total == 0:
            raise ValueError("empty stratum")
        n += total
        # Before accounting for misalignment, the original pairing is retained.
        known += hh
        possible += hh + hu + uh + uu
        # Unrestricted permutations within this stratum, preserving each margin.
        min_joint += max(0, (hh + hx + hu) + (hh + xh + uh) - total)
        max_joint += min(total - (xh + xx + xu), total - (hx + xx + ux))
    if not n:
        raise ValueError("empty cohort")
    if type(required) is not int or not 0 <= required <= n:
        raise ValueError("required must be an integer count from zero to cohort size")
    if type(max_moved) is not int or not 0 <= max_moved <= n:
        raise ValueError("max_moved must be an integer from zero to cohort size")
    lower = max(min_joint, known - max_moved // 2)
    upper = min(max_joint, possible + max_moved // 2)
    status = "MEETS" if lower >= required else "BELOW" if upper < required else "UNRESOLVED"
    if min_joint >= required or max_joint < required:
        first_ambiguous = None
    elif known >= required:
        first_ambiguous = 2 * (known - required + 1)
    elif possible < required:
        first_ambiguous = 2 * (required - possible)
    else:
        first_ambiguous = 0
    return dict(requests=n, required=required, max_moved=max_moved,
                lower=lower, upper=upper, decision=status,
                first_ambiguous_budget=first_ambiguous)


def read_tables(path):
    seen = set()
    with Path(path).open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != ["stratum", *CELLS]:
            raise ValueError("expected header stratum," + ",".join(CELLS))
        for line, row in enumerate(reader, 2):
            if (len(row) != 10 or not row[0] or row[0] != row[0].strip()
                    or row[0] in seen
                    or any(not v.isascii() or not v.isdecimal() for v in row[1:])):
                raise ValueError(f"invalid or repeated stratum at record {line}")
            seen.add(row[0])
            yield tuple(int(x) for x in row[1:])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv", type=Path)
    ap.add_argument("--required", required=True, type=int, help="minimum qualifying requests")
    ap.add_argument("--max-moved", required=True, type=int, help="maximum reassigned rows")
    args = ap.parse_args()
    try:
        result = analyze(read_tables(args.csv), args.required, args.max_moved)
    except (ValueError, OSError, csv.Error) as e:
        ap.error(str(e))
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
