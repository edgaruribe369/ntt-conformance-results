"""Two waves of positive initial grants, optional follow-up and delayed reports."""
import argparse
import json


def validate(m,n,h):
    if (not all(type(x) is int for x in (m,n,h)) or
            not (m >= 1 and n >= 1 and 0 <= h <= m)):
        raise ValueError('need positive lanes and target, with 0 <= missing <= lanes')


def price(m,n,h,q):
    """Worst cost for a common first grant. Check the nearest integer vertex."""
    s = min(m-h,max(0,(n+(1-h)*q)//(2*q)))
    return (s+h)*n+(m-s*(s+h)-h)*q, s


def plan(m,n,h):
    validate(m,n,h)
    lo,hi = 0,m-h
    while lo < hi:
        k = (lo+hi)//2
        if k*(k+h)+h >= m:
            hi = k
        else:
            lo = k+1
    k = lo
    if h == m:
        choices = [1]
    else:
        # Any point on a flat continuous minimum works before rounding.
        j = 2*k+h-int(k*(k+h)+h > m)
        choices = [max(1,n//j),(n+j-1)//j]
    cost,q,s = min((price(m,n,h,q)[0],q,price(m,n,h,q)[1]) for q in choices)
    first = [q]*m
    report = '+'*s+'?'*h+'-'*(m-h-s)
    if s+h == 0:
        report = '+'+'-'*(m-1)
    second = respond(first,n,report)
    if sum(first)+sum(second) != cost:
        raise ArithmeticError('witness mismatch')
    return dict(lanes=m,target=n,late_limit=h,reserve=cost,fixed=m*n,
                grant=q,first=first,worst_report=report,worst_second=second)


def respond(first,n,report):
    if (not first or type(n) is not int or n <= 0 or
        any(type(x) is not int or not 1 <= x <= n for x in first) or
        len(first) != len(report) or set(report)-set('+-?') or
        not set(report)&set('+?')):
        raise ValueError('invalid grants or no possible common completing lane')
    gap = n-sum(x for x,c in zip(first,report) if c=='+')
    return [max(0,gap) if c=='+' else max(0,gap-x) if c=='?' else 0
            for x,c in zip(first,report)]


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('lanes',type=int)
    p.add_argument('target',type=int)
    p.add_argument('missing',type=int)
    p.add_argument('--report',help='use + for complete, - for no output, ? for pending')
    args = p.parse_args()
    result = plan(args.lanes,args.target,args.missing)
    if args.report is not None:
        if args.report.count('?') > args.missing:
            p.error('too many late reports for this contract')
        result['second'] = respond(result['first'],args.target,args.report)
        result['actual_cost'] = sum(result['first']) + sum(result['second'])
    print(json.dumps(result,indent=2))
