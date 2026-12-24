# SPDX-License-Identifier: MIT
"""Independent job-level enumeration, scenario-tree enumeration and MILP."""
from itertools import product,combinations
from functools import lru_cache
from random import Random
from refresh import Receipt,counts,latest,viability,blackout,worst_certificate,check_interval,audit,replay,agreeable_order


def direct(jobs,cap,mem):
    # Enumerate every assignment of a receive tick to each named receipt.
    T=len(cap);best=None;valid=0
    for z in product(*(range(j.release,j.due+1) for j in jobs)):
        hits=[sum(s==t for s in z) for t in range(T)]
        sizes=[sum(s<=t<=j.keep for s,j in zip(z,jobs)) for t in range(T)]
        if any(hits[t]>cap[t] or sizes[t]>mem[t] for t in range(T)):continue
        prefix=[sum(s<=t for s in z) for t in range(T)]
        best=prefix if best is None else list(map(min,best,prefix));valid+=1
    return best,valid


def job_tree(jobs,mem,auto,q0):
    # Causal mark/recurse on actual named receipt masks, not scalar counts.
    T=len(auto);n=len(jobs);target=(1<<n)-1
    available=[sum(1<<i for i,j in enumerate(jobs) if j.release<=t) for t in range(T)]
    required=[sum(1<<i for i,j in enumerate(jobs) if j.due<=t) for t in range(T)]
    active=[sum(1<<i for i,j in enumerate(jobs) if t<=j.keep) for t in range(T)]
    @lru_cache(None)
    def dfs(t,q,done):
        if t==T:return done==target
        for c,nq in auto[t][q]:
            candidates=available[t]&~done
            z=candidates
            feasible=False
            while True:
                now=done|z
                if z.bit_count()<=c and now&required[t]==required[t] and (now&active[t]).bit_count()<=mem[t]:
                    if dfs(t+1,nq,now): feasible=True;break
                if not z:break
                z=(z-1)&candidates
            if not feasible:return False
        return True
    return dfs(0,q0,0)


def sequences(auto,q0):
    T=len(auto)
    def dfs(t,q,seq):
        if t==T: yield seq; return
        for c,nq in auto[t][q]:yield from dfs(t+1,nq,seq+[c])
    return dfs(0,q0,[])


def prefix(plan):
    out=[];s=0
    for a in plan:s+=len(a);out.append(s)
    return out


def is_feasible(v,q):return v[0][q] is not None and v[0][q][0]==0


def rng_jobs(rng,T,n,agree=True):
    jobs=[Receipt(r:=rng.randrange(T),d:=rng.randrange(r,T),rng.randrange(d,T+2)) for _ in range(n)]
    if agree:
        # Make an agreeable calendar via independently sorted releases and dues;
        # r_i<=d_i is preserved by sorting these marginal order statistics.
        jobs=[Receipt(r,d,rng.randrange(d,T+2)) for r,d in zip(sorted(j.release for j in jobs),sorted(j.due for j in jobs))]
    rng.shuffle(jobs);return jobs


def milp(jobs,cap,mem):
    import numpy as np
    from scipy.optimize import milp,Bounds,LinearConstraint
    T=len(cap); pairs=[(i,t) for i,j in enumerate(jobs) for t in range(j.release,j.due+1)]
    # Several independent linear objectives minimize each separate prefix.
    A=[];lo=[];hi=[]
    for i,j in enumerate(jobs):A.append([int(k==i) for k,t in pairs]);lo.append(1);hi.append(1)
    for t in range(T):
        A.append([int(s==t) for i,s in pairs]);lo.append(0);hi.append(cap[t])
        A.append([int(s<=t<=jobs[i].keep) for i,s in pairs]);lo.append(0);hi.append(mem[t])
    minima=[]
    for t in range(T):
        c=[int(s<=t) for i,s in pairs]
        m=milp(c,integrality=np.ones(len(pairs)),bounds=Bounds(0,1),constraints=LinearConstraint(A,lo,hi),options={'mip_rel_gap':0.0})
        if m.status==2:return None
        assert m.status==0 and abs(m.fun-round(m.fun))<1e-7
        minima.append(int(round(m.fun)))
    return minima


def brute_interval(R,D,E,cap,f):
    # Direct quadratic interval scan with independent top-f calculation.
    bound=0;T=len(cap)
    for a in range(-1,T):
        for b in range(max(0,a),T):
            available=sum(sorted(cap[a+1:b+1])[:max(0,b-a-f)])
            if a<0:
                if D[b]>available:return None
            elif D[b]>R[a]+available:return None
            else:bound=max(bound,D[b]-E[a]-available)
    return bound


def main():
    rng=Random(891237);enumerated=0;good=0;mem_good=0
    for i in range(3000):
        T=rng.randrange(1,7);n=rng.randrange(0,7);jobs=rng_jobs(rng,T,n,False);cap=[rng.randrange(4) for _ in range(T)];mem=[rng.randrange(n+1) for _ in range(T)]
        brute,k=direct(jobs,cap,[n]*T);enumerated+=k;plan=latest(jobs,cap)
        assert (brute is None)==(plan is None)
        constrained,k2=direct(jobs,cap,mem)
        if plan is not None:
            good+=1;assert prefix(plan)==brute
            v=audit(jobs,plan,cap,mem)
            assert (v is None)==(constrained is None)
            if v is not None:assert prefix(plan)==constrained;mem_good+=1
        else:assert constrained is None
    print('arbitrary-window cases',3000,'feasible bandwidth',good,'feasible with memory',mem_good,'complete feasible assignment count',enumerated)
    mo=0;mg=0
    for i in range(50):
        T=10; n=10;jobs=rng_jobs(rng,T,n,False);cap=[rng.randrange(1,4) for _ in range(T)];mem=[rng.randrange(3,11) for _ in range(T)]
        p=latest(jobs,cap);known=None if p is None or audit(jobs,p,cap,mem) is None else prefix(p)
        got=milp(jobs,cap,mem);assert got==known
        mo+=1 if got is None else T;mg+=got is not None
    print('independent assignment MILP cases 50; feasible',mg,'individual MILP objectives',mo)
    rg=0;checked=0;wins=0;witnesses=0;proofs=0
    for i in range(1700):
        T=rng.randrange(1,7);n=rng.randrange(0,7);jobs=rng_jobs(rng,T,n);R,D,E=counts(jobs,T);f=rng.randrange(min(3,T)+1);cap=[rng.randrange(4) for _ in range(T)];mem=[rng.randrange(n+1) for _ in range(T)]
        auto=blackout(cap,f);v=viability(R,D,E,mem,auto);feas=is_feasible(v,f)
        assert feas==job_tree(jobs,mem,auto,f)
        paths=list(sequences(auto,f));all_offline=True
        for path in paths:
            checked+=1;b,k=direct(jobs,path,mem);all_offline&=b is not None
        assert all_offline==feas
        if feas:rg+=1
        m,w=worst_certificate(R,D,E,cap,f);assert m==brute_interval(R,D,E,cap,f)
        if m is None:assert check_interval(R,D,E,cap,f,None,w);proofs+=1
        else:
            wins+=1
            if m>0:assert check_interval(R,D,E,cap,f,m-1,w);witnesses+=1
            B=viability(R,D,E,[m]*T,auto);assert is_feasible(B,f)
            assert m==0 or not is_feasible(viability(R,D,E,[m-1]*T,auto),f)
            # Exercise every maximal blackout trace and verify pointwise audit.
            for fs in combinations(range(T),min(f,T)):
                assert replay(jobs,cap,[m]*T,f,fs,B) is not None
    print('blackout cases 1700; feasible given memory',rg,'direct offline scenario traces',checked,'bandwidth feasible optima',wins,'minimal-memory witnesses',witnesses,'infeasible-bandwidth witnesses',proofs)
    valid=0;scenarios=0
    for i in range(600):
        T=rng.randrange(1,7);n=rng.randrange(0,7);jobs=rng_jobs(rng,T,n);R,D,E=counts(jobs,T);mem=[rng.randrange(n+1) for _ in range(T)]
        auto=[{q:[(rng.randrange(4),rng.randrange(2)) for z in range(2)] for q in range(2)} for t in range(T)]
        v=viability(R,D,E,mem,auto);b=is_feasible(v,0);assert b==job_tree(jobs,mem,auto,0)
        off=[direct(jobs,path,mem)[0] is not None for path in sequences(auto,0)];scenarios+=len(off);assert b==all(off);valid+=b
    print('general correlated finite-state cases 600; feasible',valid,'direct traces',scenarios)
    # Incomparable release/deadline order; two capacity traces share tick 0.
    jobs=[Receipt(0,3,3),Receipt(1,2,3)];mem=[1,1,2,2]
    auto=[{0:[(1,0)]},{0:[(0,0),(1,1)]},{0:[(1,0)],1:[(0,1)]},{0:[(0,0)],1:[(1,1)]}]
    assert all(direct(jobs,path,mem)[0] is not None for path in sequences(auto,0))
    assert not job_tree(jobs,mem,auto,0)
    try:agreeable_order(jobs);raise AssertionError('non-agreeable accepted')
    except ValueError:pass
    print('non-agreeable clairvoyance-gap witness verified')
    print('all checks passed')

if __name__=='__main__':main()
