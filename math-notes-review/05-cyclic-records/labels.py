"""Tabulate optimal fixed-bit fallback and error counts from complete fibres."""
from collections import defaultdict
import csv, io, sys
from pathlib import Path

def optimal(hist,b):
    labels = 1 << b
    wrong = sum((s-labels)*c for s,c in hist.items() if s>labels)
    fallback = wrong + sum(c for s,c in hist.items() if s>labels)
    return wrong,fallback

def report():
    tables = defaultdict(dict)
    with Path(__file__).with_name("histograms.csv").open() as f:
        for row in csv.DictReader(f):
            if row["statistic"] == "fiber_size":
                tables[int(row["k"]),int(row["m"])][int(row["value"])]=int(row["records"])
    data = io.StringIO()
    w = csv.writer(data,lineterminator="\n")
    w.writerow(["k","m","reference_bits","source_words","optimal_errors","optimal_fallbacks"])
    with Path(__file__).with_name("exact.csv").open() as f:
        for row in csv.DictReader(f):
            k,m=int(row["k"]),int(row["m"])
            hist=tables[k,m]
            size=sum(s*c for s,c in hist.items())
            assert size == int(row["words"])
            assert optimal(hist,0)==(size-int(row["distinct_records"]),int(row["ambiguous_words"]))
            old=(size,size)
            for b in range((max(hist)-1).bit_length()+1):
                err,fb = optimal(hist,b)
                assert 0<=err<=fb<=2*err and err<=old[0] and fb<=old[1]
                w.writerow([k,m,b,size,err,fb])
                old=(err,fb)
            assert old==(0,0)
    return data.getvalue().encode('ascii')

if __name__ == "__main__":
    path=Path(__file__).with_suffix(".csv")
    data=report()
    if "--check" in sys.argv:
        assert path.read_bytes()==data
    else:
        path.write_bytes(data)
