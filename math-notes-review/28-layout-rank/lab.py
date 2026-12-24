"""Run the published SQLite VFS fixture with the query-aware layouts."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from study import TRACE, ROOT, designs, measured, workloads, table


def main():
    sys.path.insert(0,str(TRACE))
    from importlib.util import module_from_spec, spec_from_file_location
    spec = spec_from_file_location('sqlite_trial',TRACE/'lab.py')
    lab = module_from_spec(spec)
    spec.loader.exec_module(lab)
    widths = dict(designs())
    sets = workloads()
    with TemporaryDirectory() as tmp:
        rows,version = lab.trial(Path(tmp),widths.items())
    for name,mode,kind,*counts in rows:
        if mode!='call':
            assert counts[3] == measured(sets[kind],widths[name])
    result=table('design,mode,sample,calls,returned,opens,bytes,peak_chunk_bytes',rows)
    print('SQLite',version,'calls, returned bytes, opens, encrypted input',
          *(sum(r[j] for r in rows) for j in range(3,7)))
    if sys.argv[1:]==['--write']:
        (ROOT/'observations.csv').write_text(result)
    elif sys.argv[1:] or result!=(ROOT/'observations.csv').read_text():
        raise ValueError('unexpected arguments or recorded evidence differs')
    else:
        print('Live campaign agrees with the frozen report.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    main()
