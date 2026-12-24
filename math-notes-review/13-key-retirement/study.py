"""Reproduce tables, exact witness schedules and the two manuscript figures."""
import csv
from pathlib import Path
from io import StringIO
import sys
import json
from datetime import date,timedelta
from retirement import (augment,guarantee,schedule,uniform,worst,preview_rate,verify)

ROOT=Path(__file__).resolve().parent
doc=json.loads((ROOT/'inputs.json').read_text())
C=doc['tokens_per_minute']*doc['assumed_percent']*doc['assumed_minutes']//(
    100*doc['tokens_per_operation']*doc['assumed_operations_per_commit'])
DAYS=[date(2026,1,1)+timedelta(i) for i in range(365)]


def calendars():
    holidays=set(doc['observances'])
    active=[d.weekday()<5 and d.strftime('%m-%d') not in holidays for d in DAYS]
    base=[C*int(x) for x in active]
    # Use the same annual volume as the calendar with observed holidays.
    total=sum(base)
    smooth=[total*(i+1)//365-total*i//365 for i in range(365)]
    packed=[0]*365
    eligible=[i for i,d in enumerate(DAYS) if active[i] and d.weekday() in (0,2,4)]
    for j,i in enumerate(eligible):
        packed[i]=total*(j+1)//len(eligible)-total*j//len(eligible)
    return {'daily':[C]*365,'weekday':[C*int(d.weekday()<5) for d in DAYS],
            'observed':base,'smooth':smooth,'MWF':packed}


def csvtext(header,rows):
    buf=StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(header.split())
    w.writerows(rows)
    return buf.getvalue()

def panels():
    for L in (3,5,7,10,14,21,30,60,90):
        for f in range(min(5,L-1)+1):
            for T in (120,365,730,3650):
                for fill in (25,50,75,90,100):
                    n=C*(L-f)*fill//100
                    a,b,d=uniform(T,L,n,C,f)
                    yield T,L,n,C,f,fill,a,b,d,d-b


def leads():
    for n in (30,45,60,70,75,80):
        for w in range(10):
            c=[10]*120
            p=schedule(c,10,n,2,w)
            v,trace=worst(c,10,n,2,w)
            assert v>=p.total and verify(p.moves,c,10,n)
            yield n,w,p.total,v,preview_rate(10,n,10,2,w),' '.join(map(str,trace))


def calendar_bounds(CALS):
    for name,cap in CALS.items():
        for L in range(14,46):
            for f in range(6):
                n,i=guarantee(cap,L,f)
                yield name,sum(cap),L,f,n,DAYS[i-1],DAYS[i+L-2]


def workloads(CALS):
    for name,cap in CALS.items():
        for L in (28,30,31,35):
            for f in (0,1,2,3):
                lim,_=guarantee(cap,L,f)
                for n in (300000,360000,420000,450000,480000,510000):
                    if n>lim:
                        yield name,L,f,n,lim,'',''
                        continue
                    plan=schedule(cap,L,n,f)
                    assert verify(plan.moves,cap,L,n)
                    yield name,L,f,n,lim,plan.total,len(plan.critical)


def extras(cap):
    for n in range(420000,645001,15000):
        x=augment(cap,30,n,3)
        new=[i+j for i,j in zip(cap,x)]
        assert guarantee(new,30,3)[0]>=n
        yield n,sum(x),sum(q>0 for q in x),schedule(new,30,n,3).total,' '.join(
                f'{d}={j}' for d,j in zip(DAYS,x) if j)


def paths(cap):
    n=480000
    plus=augment(cap,30,n,3)
    new=[i+j for i,j in zip(cap,plus)]
    for label,days in [('clear',()),('three',(146,147,148))]:
        p=schedule(new,30,n,3,0,days)
        assert verify(p.moves,new,30,n,days)
        a=0
        for t,(d,v,x,k) in enumerate(zip(DAYS,new,p.moves,p.cuts),1):
            a+=x
            yield label,t,d,cap[t-1],plus[t-1],0 if t in days else v,x,a,k


def chart(xrange,yrange,xt,yt,head,xlabel,lines):
    x0,x1=xrange
    y0,y1=yrange
    X=lambda x: 340*(x-x0)/(x1-x0)
    Y=lambda y: 139*(y-y0)/(y1-y0)
    body=[r'\setlength{\unitlength}{1pt}\begin{picture}(401,202)(-38,-30)\footnotesize']
    def label(x,y,s,anchor='c'):
        body.append(r'\put(%.3f,%.3f){\makebox(0,0)[%s]{%s}}'%(x,y,anchor,s))
    label(0,160,head,'l')
    for y in yt:
        body.append(r'{\color[gray]{0.85}\put(0,%.3f){\line(1,0){340}}}'%Y(y))
        label(-6,Y(y),y,'r')
    for x in xt:
        label(X(x),-10,x)
    label(170,-24,xlabel)
    for j,(title,points) in enumerate(lines):
        color=('214C64','B54D30','197562')[j]
        body.append(r'{\color[HTML]{%s}\linethickness{1.0pt}'%color)
        label(153+78*j,160,r'\textbf{%s}'%title)
        for (x,y),(s,t) in zip(points,points[1:]):
            assert y0<=min(y,t)<=max(y,t)<=y1
            body.append(r'\qbezier(%.3f,%.3f)(%.3f,%.3f)(%.3f,%.3f)'%(
                X(x),Y(y),X((x+s)/2),Y((y+t)/2),X(s),Y(t)))
        if len(points)<20:
            for x,y in points:
                body.append(r'\put(%.3f,%.3f){\makebox(0,0){\rule[-1.5pt]{3pt}{3pt}}}'%(X(x),Y(y)))
        body.append('}')
    return '\n'.join(body+[r'\end{picture}',''])


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    cals=calendars()
    cal=list(calendar_bounds(cals))
    forecast=list(leads())
    series=[(label,[(a[2],a[4]/1000) for a in cal if a[0]==name and a[3]==3])
            for label,name in [('Smooth','smooth'),('Observed','observed'),('MWF','MWF')]]
    upper=max(y for _,s in series for _,y in s)
    assert upper<=900
    curves=[('$N='+str(n)+'$',[(a[1],a[3]) for a in forecast if a[0]==n])
            for n in (60,75,80)]
    results={
        'uniform.csv':csvtext('T L N capacity f fill_percent offline_clean offline_worst causal_worst premium',panels()),
        'notice.csv':csvtext('N notice clean worst rate witness_days',forecast),
        'calendars.csv':csvtext('calendar annual L f max_cohort first_start first_end',cal),
        'work.csv':csvtext('calendar L f N max_cohort worst_work intervals',workloads(cals)),
        'staffing.csv':csvtext('N added_slots extra_days worst_work date_amount',extras(cals['observed'])),
        'plans.csv':csvtext('case t date base added realized renewed cumulative binding_end',paths(cals['observed'])),
        'notice.tex':chart((0,9),(700,1200),list(range(10)),list(range(700,1201,100)),
                           'Worst total work','Certain advance notice (epochs)',curves),
        'calendars.tex':chart((14,45),(60,900),[14,18,22,26,30,34,38,42,45],[100,300,500,700,900],
                              'Cohort (thousands)','Renewal interval (days)',series)}
    for name,s in results.items():
        p=ROOT/name
        if '--check' in sys.argv:
            if p.read_bytes()!=s.encode():
                raise ValueError('Mismatch '+name)
        else:
            p.write_bytes(s.encode())
        print(name,len(s.splitlines())-int(name.endswith('.csv')))


if __name__=='__main__':
    main()
