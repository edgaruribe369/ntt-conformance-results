"""Generate exact policies and summaries. Pass --check to verify without writing."""
import argparse
import csv
import io
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path
from majority import Problem, evaluate


EXAMPLE = (127,31,Q(1,100))
TARGETS = tuple(Q(1,i) for i in (10,20,100,1000))


def number(x):
    if isinstance(x,Q):
        with localcontext() as ctx:
            ctx.prec = 80
            return format(Decimal(x.numerator)/Decimal(x.denominator), ".14g")
    return x


def sample_law(problem,rule,margin):
    a,b = rule.early,rule.late
    e,t,pmf = evaluate(problem.n,margin,a.threshold)
    f,u,second = evaluate(problem.n,margin,b.threshold)
    if margin == problem.d:
        assert (e,t) == (a.error,a.mean) and (f,u) == (b.error,b.mean)
    mixed = tuple(rule.mix(x,y) for x,y in zip(pmf,second))
    assert sum(mixed) == 1
    return rule.mix(e,f),rule.mix(t,u),mixed


def quantile(pmf,target):
    total = 0
    for t,v in enumerate(pmf):
        total += v
        if total >= target:
            return t
    raise ValueError("Incomplete probability mass")


def percentiles(pmf):
    return [quantile(pmf,t) for t in (Q(1,2),Q(19,20),Q(99,100),Q(1))]


def verify(problem,target,rule):
    c = rule.cost
    value = rule.early.error+c*rule.early.mean
    assert value == rule.late.error+c*rule.late.mean == target+c*rule.mean
    assert rule.early.error >= target >= rule.late.error
    assert all(x <= y for x,y in zip(rule.early.threshold,rule.late.threshold))
    assert all(Q(e,problem.scale)+c*t >= value for t,e in enumerate(problem.fixed))


def cases():
    rows = [("n d target adaptive_mean fixed_n fixed_error mixed_fixed_mean "
             "mixed_fixed_short mixed_fixed_long prob_long gain_vs_mixed_percent "
             "zero_error_mean zero_error_fixed_n c early_error early_mean "
             "late_error late_mean prob_late median p95 p99 max_reads").split()]
    cert = [("n d target cost early_error early_mean late_error late_mean prob_late "
             "optimal_mean dual_value fixed_short fixed_long prob_long mixed_fixed_mean").split()]
    for n in (31,63,127,255):
        for d in (1,n//10 | 1,n//4 | 1,n//2 | 1):
            problem = Problem(n,d)
            zero = problem.design(Q(0))
            assert zero.mean == Q((problem.l+1)*(n+1),problem.k+1)
            for target in TARGETS:
                rule = problem.design(target)
                verify(problem,target,rule)
                count,i,j,w,mean = problem.fixed_design(target)
                assert rule.mean <= mean <= count
                assert (1-w)*problem.fixed[i]+w*problem.fixed[j] == target*problem.scale
                error,expected,pmf = sample_law(problem,rule,d)
                assert (error,expected) == (target,rule.mean)
                pair = [rule.cost,rule.early.error,rule.early.mean,rule.late.error,
                        rule.late.mean,rule.late_probability]
                rows.append([n,d,target,rule.mean,count,Q(problem.fixed[count],problem.scale),
                             mean,i,j,w,100*(1-rule.mean/mean),zero.mean,n-d+1,*pair,
                             *percentiles(pmf)])
                cert.append(list(map(str,[n,d,target,*pair,rule.mean,target+rule.cost*rule.mean,
                                          i,j,w,mean])))
    return rows,cert


def example():
    n,d,target = EXAMPLE
    p = Problem(n,d)
    rule = p.design(target)
    policy = [("t max_continue_early max_continue_late probability_stop_at_t "
               "probability_still_reading_after_t").split()]
    margins = [("margin ones promised error expected_reads median p95 p99 max_reads").split()]
    previous = None
    for m in range(1,n+1,2):
        err,mean,pmf = sample_law(p,rule,m)
        margins.append([m,(n+m)//2,int(m>=d),err,mean,*percentiles(pmf)])
        if m >= d:
            assert err <= target and mean <= rule.mean
        if m == d:
            remaining = 1
            for t,v in enumerate(pmf):
                remaining -= v
                policy.append([t,rule.early.threshold[t],rule.late.threshold[t],v,remaining])
        if previous:
            old_error,old_pmf = previous
            assert err <= old_error
            diff = 0
            for x,y in zip(pmf,old_pmf):
                diff += x-y
                assert diff >= 0
        previous = err,pmf
    return policy,margins


def frontier(n,d):
    """Recover every exposed vertex of the adaptive lower hull by secant queries."""
    p = Problem(n,d)
    stack = [(p.solve(Q(1)),p.solve(Q(0)))]
    while stack:
        a,b = stack.pop()
        c = (a.error-b.error)/(b.mean-a.mean)
        mid = p.solve(c)
        if mid.error+c*mid.mean == a.error+c*a.mean:
            latest = p.solve(c,True)
            assert (latest.mean,latest.error) == (b.mean,b.error)
            assert (mid.mean,mid.error) == (a.mean,a.error)
            endpoints = [x*p.scale for x in (a.mean,a.error,b.mean,b.error)]
            assert all(x.denominator == 1 for x in endpoints)
            yield [n,d,a.mean,a.error,b.mean,b.error,c,str(c),p.scale,*map(int,endpoints)]
        else:
            assert mid.error+c*mid.mean < a.error+c*a.mean
            assert a.mean < mid.mean < b.mean
            stack.extend([(mid,b),(a,mid)])


def generate(check):
    rows,cert = cases()
    rules,errors = example()
    vertices = [("n d early_mean early_error late_mean late_error cost exact_cost scale "
                 "early_read_sum early_wrong_count late_read_sum late_wrong_count").split()]
    for n,d in [(31,7),(127,31)]:
        vertices.extend(frontier(n,d))
    for name,records in (("designs",rows),("certificates",cert),("policy",rules),
                         ("margins",errors),("frontier",vertices)):
        path = Path(__file__).with_name(name+".csv")
        stream = io.StringIO()
        writer = csv.writer(stream,lineterminator="\n")
        for rec in records:
            assert len(rec) == len(records[0])
            writer.writerow(map(number,rec))
        data = stream.getvalue().encode("ascii")
        if check:
            if path.read_bytes() != data:
                raise AssertionError(f"{name}.csv mismatch")
        else:
            path.write_bytes(data)
        print(path.name,len(records)-1,"rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",help="verify files without regenerating")
    generate(parser.parse_args().check)

