"""Optimal finite additive summaries of bounded quotas. Python 3.11+."""
from itertools import product, combinations
from math import prod


class Quotas:
    def __init__(self,L,r):
        self.L,self.r=tuple(L),tuple(r)
        self.d=len(L)
        if (not L or len(r)!=len(L) or any(type(z)!=int for z in self.r+self.L)
            or any(not 1<=a<=b for a,b in zip(r,L))):
            raise ValueError("invalid quotas")
        self.s=tuple(b-a+1 for a,b in zip(r,L))
        P=prod(self.s)
        self.blocks=[P]+[P//b*a for a,b in zip(r,self.s)]
        self.states=sum(self.blocks)

    def canonical(self,x):
        if len(x)!=self.d or any(type(v)!=int for v in x):
            raise ValueError("expected an integer vector")
        def upper(t):
            return [(v-r*t)//s for v,r,s in zip(x,self.r,self.s)]
        lo,hi=-1,1
        while sum(upper(lo))<lo:
            lo*=2
        while sum(upper(hi))>=hi:
            hi*=2
        while hi-lo>1:
            mid=(lo+hi)//2
            if sum(upper(mid))>=mid:
                lo=mid
            else:
                hi=mid
        z=upper(hi)
        extra=lo-sum(z)
        cap=upper(lo)
        for j in reversed(range(self.d)):
            take=min(cap[j]-z[j],extra)
            z[j]+=take
            extra-=take
        assert extra==0 and sum(z)==lo
        return tuple(v-r*lo-s*b for v,r,s,b in zip(x,self.r,self.s,z))

    def ranges(self,block):
        for i,(r,s) in enumerate(zip(self.r,self.s)):
            if not block or i<block-1:
                yield r,s
            elif i==block-1:
                yield 0,r
            else:
                yield 0,s

    def encode(self,x):
        y=self.canonical(x)
        block=next((i+1 for i,(v,r) in enumerate(zip(y,self.r)) if v<r),0)
        index=0
        for v,(start,base) in zip(y,self.ranges(block)):
            assert 0<=v-start<base
            index=index*base+v-start
        return sum(self.blocks[:block])+index

    def unpack(self,index):
        if type(index)!=int or not 0<=index<self.states:
            raise ValueError("invalid state")
        for j,size in enumerate(self.blocks):
            if index<size:
                break
            index-=size
        digits=[]
        for start,base in reversed(list(self.ranges(j))):
            index,v=divmod(index,base)
            digits.append(v+start)
        return tuple(reversed(digits))

    def merge(self,a,b):
        return self.encode(tuple(x+y for x,y in zip(self.unpack(a),self.unpack(b))))

    def negate(self,a):
        return self.encode(tuple(-x for x in self.unpack(a)))

    def outcome(self,a):
        if type(a)!=int or not 0<=a<self.states:
            raise ValueError("invalid state")
        return a<self.blocks[0]

    def passes(self,x):
        assert all(0<=v<=u for v,u in zip(x,self.L))
        return all(v>=r for v,r in zip(x,self.r))


def witness(q,delta):
    for sign in (1,-1):
        v=tuple(sign*a for a in delta)
        if any(a<1-s for a,s in zip(v,q.s)) or max(v)<=0:
            continue
        x=tuple(max(a,r) for a,r in zip(v,q.r))
        y=tuple(a-b for a,b in zip(x,v))
        assert q.passes(x) and not q.passes(y)
        return x,y
    return None


def audit():
    check=Quotas((4,4),(3,3))
    labels=[[check.encode((x,y)) for x in range(5)] for y in range(4,-1,-1)]
    assert labels==[[13,12,15,1,3],[9,11,14,0,2],[8,10,13,12,15],
                    [5,7,9,11,14],[4,6,8,10,13]]
    assert check.merge(9,10)==0
    undo=check.negate(check.encode((1,0)))
    assert not check.outcome(check.merge(0,undo)) and check.outcome(check.merge(3,undo))
    boxes=points=pairs=merges=0
    options=[(u,r) for u in range(1,4) for r in range(1,u+1)]
    for d in (1,2,3):
        for spec in product(options,repeat=d):
            q=Quotas(*zip(*spec))
            boxes+=1
            box=list(product(*(range(n+1) for n in q.L)))
            certified=[x for x in box if not any(
                x[i]<q.r[i] and x[j]>=q.s[j] for i,j in combinations(range(d),2))]
            assert len(certified)==q.states
            assert {q.encode(x) for x in certified}==set(range(q.states))
            for x,y in combinations(certified,2):
                assert witness(q,tuple(a-b for a,b in zip(x,y)))
                pairs+=1
            code={x:q.encode(x) for x in box}
            for x,h in code.items():
                assert q.passes(x)==q.outcome(h)
                if q.passes(x):
                    assert q.unpack(h)==x
                assert q.encode(q.unpack(h))==h
                assert q.merge(h,q.negate(h))==q.encode((0,)*d)
                points+=1
                for i in range(d):
                    column=tuple(a+int(i==j)*s for j,(a,s) in enumerate(zip(q.r,q.s)))
                    assert q.encode(tuple(a+b for a,b in zip(x,column)))==h
                for y,k in code.items():
                    z=tuple(a+b for a,b in zip(x,y))
                    if z in code:
                        assert q.merge(h,k)==code[z]
                        merges+=1
    print("boxes, points, witness pairs, merges",boxes,points,pairs,merges)
    for L,r in [((3,4,5),(2,2,4)),((24,)*4,(23,)*4),((100,)*8,(95,)*8),
                ((64,)*6,(1,)*6),((100,)*8,(100,)*8),((1000,)*16,(995,)*16)]:
        q=Quotas(L,r)
        print(len(L),L[0],r[0],q.states,(q.states-1).bit_length(),
              (prod(v+1 for v in L)-1).bit_length())
        a=q.encode(tuple(10**45+j for j in range(q.d)))
        assert q.merge(a,q.negate(a))==q.encode((0,)*q.d)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit()
