"""Campaign schedule. Actual successes beyond visible receipts are hidden from response."""
from planner import plan, respond
from messages import encode, code


def campaign():
    for h in range(17):
        optimum = plan(16,1024,h)
        report = optimum['worst_report']
        for c,tag in (('+','visible'),('?','hidden')):
            if c not in report:
                continue
            j = report.index(c)
            truth = [x=='+' or i==j for i,x in enumerate(report)]
            yield tag,h,1024,optimum['first'],truth,j,report,-1
    for s in range(1,6):
        mask = (1<<s)-1
        report = '+'*s+'-'*(9-s)
        yield 'byte',0,6,[1]*9,[i<s for i in range(9)],s-1,report,encode(mask)


def recourse(first,n,report,label):
    if label >= 0:
        return list(code()[label])
    return respond(first,n,report)


FIELDS = ['trial','model','late','target','receipt','label','common_lane','first',
          'second','initial_done','final_done','committed','workers','busy','exits',
          'round_trips','plaintext_bytes']
