"""Reproduce the optional aggregate from the pinned original Parquet file."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from datetime import timezone
import sys

ROOT = Path(__file__).resolve().parent
SHA = "ae9d5512687e86a890ba9156c325e6defecd6ffdb332a3bd660fa87ffc72ef5e"
PANEL = tuple(frozenset(s.split()) for s in (
    "asia-east1 asia-east2 asia-northeast1 asia-northeast2 asia-northeast3 "
    "asia-south1 asia-south2 asia-southeast1",
    "europe-central2 europe-north1 europe-southwest1 europe-west1 europe-west2 "
    "europe-west3 europe-west4 europe-west6",
    "us-central1 us-east1 us-east4 us-east5 us-south1 us-west1 us-west2 us-west3"
))


def aggregate(records):
    """One vote per GCP impact group, regardless of product or row multiplicity."""
    regions, years = defaultdict(set), {}
    for provider, key, code, year in records:
        if provider == "gcp":
            regions[key].add(code or "")
            years[key] = min(years.get(key, year), year)
    cells = Counter((years[k], *(len(r & bucket) for bucket in PANEL), int("" in r))
                    for k, r in regions.items() if years[k] in (2023, 2024))
    return "year,asia,europe,us,blank,groups\n" + "".join(
        ",".join(map(str, (*t, weight))) + "\n" for t, weight in sorted(cells.items()))


def check(path):
    import pyarrow.parquet as pq  # Only required here. Study and tests use the CSV.
    if sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Expected pinned cloud_impacts.parquet. See README.md")
    keys = ["provider", "incident_id", "region", "start_time"]
    table = pq.read_table(path, columns=keys)
    def year(t):
        return t.astimezone(timezone.utc).year if t.tzinfo else t.year
    actual = aggregate((p, i, g, year(t)) for p, i, g, t
                       in zip(*(table[k].to_pylist() for k in keys)) if p == "gcp")
    if actual != (ROOT / "footprint.csv").read_text():
        raise ValueError("Mismatch with archived counts")
    print(f"Reproduced footprint.csv from {table.num_rows} raw rows")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
