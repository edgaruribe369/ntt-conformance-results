"""SQLite collector and seven-batch replay for complete 5 x 5 campaigns.

Input columns are writer,reader,case,miss or the bundled lab's ten columns.
Integers start at zero. No keys, ciphertext or record contents are needed.
"""
from pathlib import Path
from contextlib import closing
import argparse
import csv
import json
import sqlite3
import sys

from reports import MASKS, SCHEMA, recover
from cover_check import LAYOUTS, LIMITS

ROOT=Path(__file__).resolve().parent
LAB='writer reader case bytes aad_bytes generation floor authenticated exact eligible'.split()
FIELDS=['writer','reader','case','miss']


def sql():
    def axis(mask):
        return ','.join(str(i) for i in range(5) if mask>>i & 1)
    terms=[f'  SUM(CASE WHEN writer IN ({axis(u)}) AND reader IN ({axis(v)}) '
           f'THEN miss ELSE 0 END) AS c{i:02d}' for i,(u,v) in enumerate(MASKS)]
    return ('-- Apply only to a complete, deduplicated single campaign.\nSELECT\n'
            +',\n'.join(terms)+'\nFROM route_results;\n')


def aggregate(path,bound,ordered=False):
    if type(bound)!=int or not 1<=bound<=10**8:
        raise ValueError('bound must be a positive integer up to 100 million')
    with closing(sqlite3.connect(':memory:')) as conn:
        conn.execute('create table route_results(writer integer,reader integer,'
                     'case_id integer,miss integer,primary key(writer,reader,case_id))')
        with Path(path).open(newline='') as f:
            src=csv.reader(f)
            names=next(src,None)
            if names not in (FIELDS,LAB):
                raise ValueError('unexpected header')
            for line in src:
                if len(line)!=len(names):
                    raise ValueError('unexpected field count')
                w,r,k,*out=map(int,line)
                if names==LAB:
                    size,aad,g,floor,auth,exact,eligible=out
                    if (auth!=1 or exact!=1 or eligible!=int(g>=floor)
                            or floor!=r+2 or not 1<=g<=6 or size<0 or aad<12):
                        raise ValueError('cannot interpret lab result')
                    miss=1-eligible
                else:
                    miss,=out
                if not (0<=w<5 and 0<=r<5 and 0<=k<bound and miss in (0,1)):
                    raise ValueError('invalid route, case or outcome')
                try:
                    conn.execute('insert into route_results values (?,?,?,?)',(w,r,k,miss))
                except sqlite3.IntegrityError as exc:
                    raise ValueError('duplicate case within route') from exc
        n=conn.execute('select count(*) from route_results').fetchone()[0]
        if n!=25*bound:
            raise ValueError(f'incomplete campaign, got {n} of {25*bound} events')
        if ordered and conn.execute(
                'select 1 from route_results a join route_results b on a.writer=b.writer '
                'and a.case_id=b.case_id and a.reader+1=b.reader where a.miss>b.miss limit 1'
                ).fetchone():
            raise ValueError('outcomes do not follow nested exclusions')
        query=(ROOT/'counters.sql').read_text()
        if query!=sql():
            raise ValueError('SQL does not match the mask list')
        return list(conn.execute(query).fetchone())


def headers(campaign,bound,ordered):
    if type(campaign)!=str or not campaign.strip() or type(ordered)!=bool:
        raise ValueError('supply a nonempty campaign identifier and an explicit layout')
    if type(bound)!=int or not 1<=bound<=LIMITS[int(ordered)]:
        raise ValueError('outside certified capacity for this layout')
    return dict(campaign=campaign,bound=bound,ordered=ordered,schema=SCHEMA)


def pack(source,dest,campaign,bound,ordered=False):
    header=headers(campaign,bound,ordered)
    values=aggregate(source,bound,ordered)
    dest=Path(dest)
    dest.mkdir(exist_ok=False)
    for j,indices in enumerate(LAYOUTS[int(ordered)]):
        record=dict(header,batch=j,values=[values[k] for k in indices])
        (dest/f'batch-{j}.json').write_text(json.dumps(record)+'\n')
    return values


def unpack(folder,campaign,bound,ordered=False,omit=None):
    header=headers(campaign,bound,ordered)
    values=[None]*28
    if omit is not None and (type(omit)!=int or not 0<=omit<7):
        raise ValueError('invalid batch')
    lost=[]
    for j,indices in enumerate(LAYOUTS[int(ordered)]):
        path=Path(folder)/f'batch-{j}.json'
        if j==omit or not path.exists():
            lost.append(j)
            continue
        row=json.loads(path.read_text())
        template=dict(header,batch=j)
        if (type(row)!=dict or set(row)!=set(template)|{'values'} or
                any(type(row[k])!=type(v) or row[k]!=v for k,v in template.items())):
            raise ValueError('batch header mismatch')
        data=row['values']
        if type(data)!=list or len(data)!=4 or any(type(x)!=int for x in data):
            raise ValueError('invalid batch values')
        for i,v in zip(indices,data):
            values[i]=v
    result=recover(dict(schema=SCHEMA,bound=bound,readings=values),ordered=ordered)
    return dict(result,missing_batches=lost,campaign=campaign)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(required=True,dest='action')
    for mode in ('pack','recover'):
        p=sub.add_parser(mode)
        if mode=='pack':
            p.add_argument('csv',type=Path)
        p.add_argument('folder',type=Path)
        p.add_argument('--campaign',required=True)
        p.add_argument('--bound',required=True,type=int)
        p.add_argument('--ordered',action='store_true',help='require nested exclusions in reader order')
        if mode=='recover':
            p.add_argument('--omit',type=int,choices=range(7),help='simulate one missing batch')
    a=parser.parse_args()
    info=(a.folder,a.campaign,a.bound,a.ordered)
    try:
        if a.action=='pack':
            pack(a.csv,*info)
            print('Wrote seven batches to',a.folder)
        else:
            result=unpack(*info,a.omit)
            print(json.dumps(result,indent=2))
            if result['status']!='unique':
                sys.exit(2)
    except (OSError,ValueError,sqlite3.Error) as exc:
        parser.error(str(exc))


if __name__=='__main__':
    main()
