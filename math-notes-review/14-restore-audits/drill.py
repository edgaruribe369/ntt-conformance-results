"""Exact finite restore drills on equally sized archives. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, prod


def partitions(total, size, upper, lower=0):
    """Nonincreasing bounded vectors of given sum and length."""
    if size == 0:
        if total == 0:
            yield ()
        return
    if not size*lower <= total <= size*upper:
        return
    for x in range(min(upper,total-(size-1)*lower), (total-1)//size, -1):
        for tail in partitions(total-x,size-1,x,lower):
            yield (x,)+tail


def profiles(m, n, setup, cap, budget):
    if m < 1 or not 1 <= cap <= n or min(budget,setup)<0:
        raise ValueError("invalid population, cap, or budget")
    plans = []
    for a in range(1,m+1):
        d = min(budget-a*setup, a*cap)
        if d < a:
            break
        if d == a*cap and a < m and budget >= a*(cap+setup)+setup+1:
            continue
        for v in partitions(d,a,cap,1):
            plans.append(v+(0,)*(m-a))
    return tuple(plans or [(0,)*m])


@lru_cache(maxsize=250000)
def _count(n, t, bad, grace):
    """Sum of numbers of clean draws over ordered placements of nonzero counts."""
    if not bad or grace >= sum(bad):
        return prod(comb(n,i) for i in t)*prod(range(len(t)-len(bad)+1,len(t)+1))
    total = 0
    x = bad[0]
    for d,c in Counter(t).items():
        rem = list(t)
        rem.remove(d)
        for j in range(max(0,d-(n-x)),min(grace,d,x)+1):
            total += (c*comb(x,j)*comb(n-x,d-j)*
                      _count(n,tuple(rem),bad[1:],grace-j))
    return total


def miss(n, t, x, grace=0):
    """Probability of at most 'grace' selected failures after uniform relabeling."""
    if len(t)!=len(x) or not t or min(t+x)<0 or max(t+x)>n or grace<0:
        raise ValueError("incompatible depth, population or tolerance")
    bad = tuple(sorted((a for a in x if a),reverse=True))
    denominator = prod(comb(n,i) for i in t)*prod(range(len(t)-len(bad)+1,len(t)+1))
    return Q(_count(n,tuple(sorted(t,reverse=True)),bad,grace),denominator)


def pooled(population, d, k, grace=0):
    return Q(sum(comb(k,j)*comb(population-k,d-j)
                 for j in range(min(k,d,grace)+1)),comb(population,d))


def pair_rows(n, t, k=2):
    """Conditional-average lower-bound columns for the zero-tolerance game."""
    m,d = len(t),sum(t)
    size = m*n
    if min(n,m,k)<2 or k>size:
        raise ValueError("require at least two archives, slots and failures")
    if size-d<k:
        return (Q(0),Q(0))
    common = Q(comb(size-d-2,k-2),comb(size-2,k-2))
    within = sum((n-u)*(n-u-1) for u in t)
    across = (size-d)*(size-d-1)-within
    return common*Q(within,m*n*(n-1)), common*Q(across,m*(m-1)*n*n)


def dot(a,b):
    if len(a)!=len(b):
        raise ValueError("size mismatch")
    return sum((x*y for x,y in zip(a,b)),Q(0))


def simplex(matrix):
    """Solve min_row max_column expectation by an exact Bland-rule simplex.

    Maximize sum(y) subject to (matrix+1)^T y<=1, y>=0. Last row has
    negative reduced costs. Its final slack entries are the dual solution.
    """
    matrix = tuple(zip(*matrix))
    m,n = len(matrix),len(matrix[0])
    tableau = [[Q(v)+1 for v in row]+[Q(i==j) for j in range(m)]+[Q(1)]
               for i,row in enumerate(matrix)]
    tableau += [[Q(-1)]*n+[Q(0)]*(m+1)]
    basic = [n+i for i in range(m)]
    while True:
        col = next((j for j,v in enumerate(tableau[-1][:-1]) if v<0),None)
        if col is None:
            break
        _,_,i = min((row[-1]/row[col],basic[i],i)
                    for i,row in enumerate(tableau[:-1]) if row[col]>0)
        pivot = tableau[i][col]
        base = [v/pivot for v in tableau[i]]
        for j,row in enumerate(tableau):
            if j!=i and row[col]:
                factor = row[col]
                tableau[j] = [u-factor*v for u,v in zip(row,base)]
        basic[i] = col
        tableau[i] = base
    z = tableau[-1][-1]
    y = [Q(0)]*n
    for i,j in enumerate(basic):
        if j<n:
            y[j] = tableau[i][-1]/z
    return 1/z-1, tuple(y), tuple(u/z for u in tableau[-1][n:-1])


def game(M):
    """Restrict to best responses, then certify against all columns and rows."""
    r,c = len(M),len(M[0])
    if not c or any(len(row)!=c or min(row)<0 for row in M):
        raise ValueError("expected a nonnegative matrix")
    I,J = [min(range(r),key=lambda i:max(M[i]))], [0]
    while True:
        value,u,v = simplex([[M[i][j] for j in J] for i in I])
        up,j = max((dot(u,[M[i][j] for i in I]),j) for j in range(c))
        lo,i = min((dot(v,[M[i][j] for j in J]),i) for i in range(r))
        if lo==up==value and sum(u)==sum(v)==1 and min(u+v)>=0:
            return value, {i:w for i,w in zip(I,u) if w}, {j:w for j,w in zip(J,v) if w}
        if up>value and j not in J:
            J.append(j)
        elif lo<value and i not in I:
            I.append(i)
        else:
            raise ArithmeticError("invalid primal/dual certificate")


def solve(m,n,setup,cap,budget,k,grace=0):
    if not 1<=k<=m*n or grace<0:
        raise ValueError("invalid threshold")
    ts = profiles(m,n,setup,cap,budget)
    xs = tuple(partitions(k,m,n))
    M = tuple(tuple(miss(n,t,x,grace) for x in xs) for t in ts)
    value,pr,du = game(M)
    fixed = min((max(row),t) for row,t in zip(M,ts))
    lookup = lambda names,probs: {names[i]:p for i,p in probs.items()}
    return value,lookup(ts,pr),lookup(xs,du),fixed


def uniform_loss(n, t, x):
    """Exactly one uniformly random selected result is lost, if any was selected."""
    z = miss(n,t,x)
    return z+(miss(n,t,x,1)-z)/sum(t) if sum(t) else Q(1)


def prefix(n, t, x, k, grace=0):
    """Uniformly complete the marked pattern x to a total of k failures."""
    size,d,j = n*len(t),sum(t),sum(x)
    if not j<=k<=size:
        raise ValueError("invalid anchor count")
    total = prev = Q(0)
    for h in range(min(j,d,grace)+1):
        cum = miss(n,t,x,h)
        if cum>prev:
            total += (cum-prev)*pooled(size-j,d-h,k-j,grace-h)
        prev = cum
    return total


def hierarchy(m,n,setup,cap,budget,k,j,grace=0):
    ts = profiles(m,n,setup,cap,budget)
    xs = tuple(partitions(j,m,n))
    M = tuple(tuple(prefix(n,t,x,k,grace) for x in xs) for t in ts)
    lo,p,q = game(M)
    hi = max(dot(tuple(p.values()),[miss(n,ts[i],x,grace) for i in p])
             for x in partitions(k,m,n))
    return lo,hi,len(ts),len(xs)


def draw_plan(rng):
    """Sample indices for the 5/8 implementation. rng supplies randrange and sample.

    Demonstration only. It neither reads data nor contacts an operational service.
    """
    t = ([5,5,4]+[3]*7 if rng.randrange(8)<5 else
         [5]*5+[4,3,3,3,0])
    rng.shuffle(t)
    return tuple(tuple(sorted(rng.sample(range(8),a))) for a in t)
