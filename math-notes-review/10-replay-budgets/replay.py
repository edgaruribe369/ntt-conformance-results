"""Exact checkpoint schedules. Integer values are scaled by Q**(n+s)."""
from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class Model:
    n: int = 90           # useful slots
    c: int = 2            # slots per save
    r: int = 3            # recovery slots
    P: int = 1            # per-slot interruption probability P / Q
    Q: int = 96

    def __post_init__(self):
        if (self.n < 1 or self.c < 1 or self.r < 0 or not 0 < self.P < self.Q or
                not all(type(v) == int for v in vars(self).values())):
            raise ValueError('invalid model')


def candidates(n, c, m):
    """All nondominated candidates needed for a fixed count m."""
    if m == 0:
        yield (n,)
        return
    for f in range(1, n-m+1):
        a, z = divmod(n-f, m)
        if a + bool(z) <= f+1 and f <= a+c+1:
            yield (a,)*(m-z) + (a+1,)*z + (f,)


def evaluate(M, plan, S, retries):
    """Fixed-plan CDF at each slack, extra failed saves 0..retries.
    retries=None gives unrestricted retries. Scale at s is Q**(n+s).
    """
    if min(plan) < 1 or sum(plan) != M.n or (retries is not None and retries < 0):
        raise ValueError('invalid fixed schedule')
    c, r, p, q = M.c, M.r, M.P, M.Q
    H = S - c*(len(plan)-1)
    B = 0 if retries is None else retries
    if H < 0:
        return [[0]*(S+1) for _ in range(B+1)]
    a = [(q-p)**j for j in range(M.n+c+1)]
    w = [0]+[p*q**r*x for x in a]
    out = [[q**h for h in range(H+1)] for _ in range(B+1)]
    for i in reversed(range(len(plan))):
        k = plan[i]
        L = k + c*(i+1 < len(plan))
        new = []
        for b in range(B+1):
            row = []
            for h in range(H+1):
                value = a[L]*out[b][h]
                for j in range(1, min(h-r, L)+1):
                    if j <= k or retries is None:
                        value += w[j]*row[h-r-j]
                    elif b:
                        value += w[j]*new[b-1][h-r-j]
                row.append(value)
            new.append(row)
        out = new
    return [[0]*(S-H)+row for row in out]


def mean(M, plan):
    """Mean time with unlimited retries in slots."""
    return (Fraction(M.Q, M.P)+M.r)*sum(
        Fraction(M.Q, M.Q-M.P)**(k+M.c*(i+1 < len(plan)))-1
        for i,k in enumerate(plan))


def mean_best(M):
    return min((mean(M, plan),plan) for m in range(M.n)
               for plan in candidates(M.n,M.c,m))


def fixed(M, S, B, unlimited=False):
    """Optimize a common schedule. Cell stores (numerator, one best plan).
    At unlimited retries B caps planned saves only.
    """
    best = [[(0,()) for _ in range(S+1)] for _ in range(B+1)]
    for m in range(min(B,M.n-1,S//M.c)+1):
        for z in candidates(M.n,M.c,m):
            V = evaluate(M,z,S,None if unlimited else B-m)
            for b in range(m,B+1):
                for s,value in enumerate(V[0 if unlimited else b-m]):
                    if value > best[b][s][0]:
                        best[b][s] = value,z
    return best


def adaptive(M, S, B):
    """Deadline-optimal adaptive control. F[b][s][n], first[b][s][n].
    n useful slots remain at a fresh restart. A first move of n finishes.
    """
    c,r,p,q,N = M.c,M.r,M.P,M.Q,M.n
    a = [(q-p)**j for j in range(N+c+1)]
    w = [0]+[p*q**r*x for x in a]
    F = [[[0]*(N+1) for _ in range(S+1)] for _ in range(B+1)]
    first = [[[0]*(N+1) for _ in range(S+1)] for _ in range(B+1)]
    for b in range(B+1):
        for s in range(S+1):
            current = F[b][s]
            current[0] = q**s
            pref = [[0]*(min(N+c,max(0,s-r))+1) for _ in range(2)]
            for n in range(1,N+1):
                end = min(n+c,max(0,s-r))
                for loss in range(1+int(b>0 and s>=c)):
                    f = F[b-loss]
                    v = pref[loss]
                    for j in range(1,end+1):
                        v[j] = v[j-1]+w[j]*f[s-r-j][n]
                value,k0 = a[n]*q**s+pref[0][min(end,n)],n
                if b and s>=c:
                    g = F[b-1][s-c]
                    v,t = pref
                    for k in range(1,n):
                        j = min(k,end)
                        cand = a[k+c]*g[n-k]+v[j]+t[min(k+c,end)]-t[j]
                        if cand>value:
                            value,k0 = cand,k
                current[n] = value
                first[b][s][n] = k0
    return F, first


def trace(M,first,n,s,b):
    """Path from a fresh decision state without future failures."""
    z=[]
    while n:
        k = first[b][s][n]
        assert 0<k<=n
        z.append(k)
        n -= k
        s -= M.c
        b -= 1
    return tuple(z)


def reserve(M,H,B):
    """Minimum slack W[h][b][n] under at most h slot failures."""
    W = [[[0]*(M.n+1) for b in range(B+1)] for h in range(H+1)]
    for h in range(1,H+1):
        for b in range(B+1):
            for n in range(1,M.n+1):
                best = n+M.r+W[h-1][b][n]
                if b:
                    loss = M.r+W[h-1][b-1][n]
                    for k in range(1,n):
                        best = min(best, M.c+max(W[h][b-1][n-k],k+loss))
                W[h][b][n] = best
    return W


def fixed_reserve(M,h,b):
    """Minimum slack, fixed plan, no adaptation after any failure."""
    if not h:
        return 0
    return min(m*M.c+h*(M.r+max(M.c+1 if m else 0,
                      (M.n+m*M.c+m)//(m+1)))
               for m in range(1+min(M.n-1,max(0,b-h))))


def guarded(M,S,B,H):
    """Maximize success subject to survival of any H failures.
    Baseline policy starts with no pathwise constraint.
    None indicates an infeasible state.
    """
    N,c,r,p,q = M.n,M.c,M.r,M.P,M.Q
    W = reserve(M,H,B)
    a = [(q-p)**j for j in range(N+c+1)]
    w = [0]+[p*q**r*x for x in a]
    F,first = adaptive(M,S,B)
    for h in range(1,H+1):
        prev = F
        F = [[[None]*(N+1) for s in range(S+1)] for b in range(B+1)]
        first = [[[None]*(N+1) for s in range(S+1)] for b in range(B+1)]
        for b in range(B+1):
            for s in range(S+1):
                F[b][s][0] = q**s
                for n in range(1,N+1):
                    if W[h][b][n]>s:
                        continue
                    # Prefix values only needed as far as feasible.
                    vs = []
                    for br in (b,b-1):
                        v = [0]
                        if br>=0:
                            for j in range(1,min(n+c,s-r-W[h-1][br][n])+1):
                                v.append(v[-1]+w[j]*prev[br][s-r-j][n])
                        vs.append(v)
                    v,t=vs
                    best,k0=None,None
                    if n<len(v):
                        best,k0 = a[n]*q**s+v[n],n
                    if b and s>=c:
                        for k in range(1,min(n,len(t)-c)):
                            sub=F[b-1][s-c][n-k]
                            if sub is None:
                                continue
                            cand=a[k+c]*sub+v[k]+t[k+c]-t[k]
                            if best is None or cand>best:
                                best,k0=cand,k
                    assert best is not None
                    F[b][s][n],first[b][s][n]=best,k0
    return F,first
