"""Independent runners for the supplemental experiments in papers 03-05."""
import sys
from pathlib import Path
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent / "lab" / "tests"))
if not __debug__:
    raise RuntimeError("Run without -O so assertions are active")

# Paper 03. Number of workers, grants, matching owners and later reuses.
from test_coordination import (Barrier, Path, ThreadPoolExecutor,
                               closing, reserve, sqlite3, tempfile)
for n in (1, 2, 8, 16):
    grants = matches = later = 0
    for trial in range(25):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "units.db"
            with closing(sqlite3.connect(path)) as db, db:
                db.execute("CREATE TABLE units (epoch TEXT NOT NULL, "
                           "unit TEXT NOT NULL, job TEXT, "
                           "PRIMARY KEY(epoch,unit))")
                db.execute("INSERT INTO units VALUES ('e1','u1',NULL)")
            barrier = Barrier(n, timeout=15)
            def claim(i):
                barrier.wait()
                return reserve(path, "e1", "u1", f"job{i}")
            with ThreadPoolExecutor(max_workers=n) as pool:
                out = list(pool.map(claim, range(n)))
            assert sum(out) == 1
            grants += sum(out)
            with closing(sqlite3.connect(path)) as db:
                owner = db.execute("SELECT job FROM units").fetchone()[0]
            assert owner == f"job{out.index(True)}"
            matches += 1
            for j in (owner, "other"):
                later += reserve(path, "e1", "u1", j)
    assert (grants, matches, later) == (25, 25, 0)
    print(n, grants, matches, later)

# Paper 04. Cumulative saving after periodic downloads.
for key in (322500, 323000, 323500):
    last = 0
    for n in range(1, 50001):
        d = (n + 125) // 126
        if key*d + 886*n >= 56*d + 3464*n:
            last = n
    assert last + 1 == {322500:16886, 323000:21422, 323500:29108}[key]
    print(key, last + 1)

# Paper 05. Exact route subsets.
from test_ledgers import Right, Route, check_continuity
from itertools import product
a, b = Right("Alice", "exit"), Right("Bob", "exit")
j = Right("Alice", "exit", frozenset({"Bob"}))
routes = [Route(r, t+d) for r, t in [(a,8), (b,10), (j,8)]
          for d in (-1, 0, 1)]
count = 0
for mask in product((False, True), repeat=len(routes)):
    chosen = [r for r, m in zip(routes, mask) if m]
    expected = any(mask[:2]) and any(mask[3:5]) and not any(mask[6:])
    try:
        check_continuity({a:8, b:10}, chosen)
        actual = True
    except ValueError:
        actual = False
    assert actual == expected
    count += actual
assert count == 36

print("Accepted", count, "out of", 2**len(routes), "route menus")
