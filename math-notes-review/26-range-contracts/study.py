"""Compute optimal drift transitions for three recorded SQLite workloads."""
from pathlib import Path
import csv
from io import StringIO
from fractions import Fraction
from planner import Model, frontier, envelope, choose, peak, costs, thresholds

ROOT=Path(__file__).resolve().parent
MODEL=Model(128,16,16,4096,16)


def get(name):
    with (ROOT/'trace'/(name+'.csv')).open(newline='') as f:
        return [(int(r['start']),int(r['end'])) for r in csv.DictReader(f)]


TRACES={key:get(key) for key in ('fit','shift','holdout')}
TRAIN=dict(fit=TRACES['fit'],shift=TRACES['shift'],pooled=TRACES['fit']+TRACES['shift'])


def table(rows):
    f=StringIO()
    w=csv.writer(f,lineterminator='\n')
    w.writerows(rows)
    return f.getvalue()


def lengths(row):
    return ' '.join(map(str,row))


def paths():
    return {name:frontier(MODEL,requests) for name,requests in TRAIN.items()}


def joined(frontiers):
    rows=[['sample','worst_excess','total_excess','start_radius','layout']]
    for name,pts in frontiers.items():
        starts={w:str(x) for x,(w,_,_) in envelope(pts,len(TRAIN[name]))}
        for w,d,l in pts:
            rows.append([name,w,d,starts.get(w,''),lengths(l)])
    return table(rows)


def layouts(frontiers):
    hull={s:envelope(pts,len(TRAIN[s])) for s,pts in frontiers.items()}
    def select(name,r):
        return choose(hull[name],Fraction(r))[2]
    return dict(equal=(8,)*16,fit=select('fit',0),shift=select('shift',0),
                pooled=select('pooled',0),drift03=select('fit','0.03'),
                drift10=select('fit','0.10'),pooled20=select('pooled','0.20'),
                cap=next(l for w,d,l in frontiers['fit'] if w==65632),
                equal32=(4,)*32)


def design_table(frontiers):
    rows=[['design','layout','worst_excess','fit_bytes','shift_bytes','holdout_bytes']]
    for name,l in layouts(frontiers).items():
        model=MODEL._replace(chunks=len(l))
        rows.append([name,lengths(l),peak(model,l),*(costs(model,q,l) for q in TRACES.values())])
    return table(rows)


if __name__=='__main__':
    import sys
    f=paths()
    for path,data in [('layouts.csv',design_table(f)),('frontiers.csv',joined(f))]:
        if sys.argv[1:]==['--write']:
            (ROOT/path).write_text(data)
        else:
            assert data==(ROOT/path).read_text()
    print(design_table(f))
    print(thresholds(MODEL))
