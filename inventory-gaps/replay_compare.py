"""Cross-check each archived railway experiment using the main selector."""
# SPDX-License-Identifier: MIT
from argparse import ArgumentParser
from csv import DictReader
from pathlib import Path
from choose import select
from inventory import bounds
from railway_dropout import CAPACITY, DEMAND, WIDTH, load


def verify(folder):
    by_route = {}
    for route in ("COW","T12"):
        elapsed,rates = load(route,folder)
        changes = [dt*DEMAND for dt in elapsed]
        stock = [CAPACITY]
        for dt,r in zip(elapsed,rates):
            stock.append(min(CAPACITY,max(0,stock[-1]+dt*(min(r,2*DEMAND)-DEMAND))))
        by_route[route] = (changes,stock)

    count = 0
    with Path(__file__).with_name("railway_dropout.csv").open(newline="") as stream:
        for row in DictReader(stream):
            a = int(row["start_index"])
            ups,levels = by_route[row["route"]]
            u = ups[a:a+WIDTH]
            x = levels[a:a+WIDTH+1]
            limit = int(row["limit"])
            keep = select(CAPACITY,u,u,x,limit)
            assert len(keep)==int(row["optimum"])
            result = bounds(CAPACITY,u,u,{i:x[i] for i in keep})
            assert result.greatest<=limit
            count += 1
    assert count==430
    print(count,"railway blocks matched the independent selector")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("archive_directory",type=Path)
    verify(parser.parse_args().archive_directory)
