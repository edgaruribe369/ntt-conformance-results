# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""A small mathematical lab on the number of sibling digests in a Merkle proof.

Run with Python 3.10 or later. No third-party packages, network or keys.
Bit zero is block 1. Pattern zero omits A,B and pattern one omits B,C.
An integer tree denotes a leaf index. A pair denotes its two child trees.
"""
from collections import Counter
from hashlib import sha256


def require(ok):
    if not ok:
        raise AssertionError("A predicted count or root did not match")


def join(nodes):
    if len(nodes) == 1:
        return nodes[0]
    mid = len(nodes)//2
    return join(nodes[:mid]), join(nodes[mid:])


def layout(b, word):
    blocks = []
    for i in range(b):
        a, m, c, d = range(4*i,4*i+4)
        blocks.append((a,((m,c),d)) if (word>>i)&1 else (((a,m),c),d))
    return join(blocks)


def hidden(b, word):
    return sum(3 << (4*i+((word>>i)&1)) for i in range(b))


def reordered(b, side):
    # Both layouts have the SAME left-to-right order A1, all Bs, C1, then rest.
    bs = join([4*i+1 for i in range(b)])
    rest = join([j for j in range(4*b) if j%4!=1 and j not in (0,2)])
    if side == 0:
        return (0,bs),(2,rest)
    return (0,(bs,2)),rest


def leaves(tree):
    if isinstance(tree,int):
        return [tree]
    return leaves(tree[0])+leaves(tree[1])


def components(tree, mask):
    """Prune each maximal fully omitted subtree and count its one digest."""
    if isinstance(tree,int):
        return int(bool(mask & (1<<tree))), bool(mask & (1<<tree))
    a, x = components(tree[0],mask)
    b, y = components(tree[1],mask)
    return (1,True) if x and y else (a+b,False)


def digest(left,right):
    return sha256(b"\x01"+left+right).digest()


def leaf(i):
    return sha256(b"\x00"+i.to_bytes(4,"big")).digest()


def seal(tree):
    """Index public toy leaf digests once for a fixed shape."""
    if isinstance(tree,int):
        return 1<<tree,leaf(tree),None
    a,b = seal(tree[0]),seal(tree[1])
    return a[0]|b[0],digest(a[1],b[1]),(a,b)


def prove(t,mask,proof):
    if t[0]&mask == t[0]:
        proof.append(t[1])
    elif t[2] is not None:
        for child in t[2]:
            prove(child,mask,proof)


def rebuild(tree,mask,proof):
    if all(mask & (1<<i) for i in leaves(tree)):
        return next(proof)
    if isinstance(tree,int):
        return leaf(tree)
    return digest(rebuild(tree[0],mask,proof),rebuild(tree[1],mask,proof))


def syndrome(x):
    total = 0
    for i in range(x.bit_length()):
        if (x>>i)&1:
            total ^= i+1
    return total


def hamming_lab():
    b=7
    centers=[x for x in range(1<<b) if syndrome(x)==0]
    require(len(centers)==16)
    nearest=Counter()
    checked=0
    for c in centers:
        tree=layout(b,c)
        t=seal(tree)
        require(leaves(tree)==list(range(4*b)))
        for x in range(1<<b):
            proof=[]
            mask=hidden(b,x)
            prove(t,mask,proof)
            require(len(proof)==b+(x^c).bit_count()==components(tree,mask)[0])
            stream=iter(proof)
            require(rebuild(tree,mask,stream)==t[1] and next(stream,None) is None)
            checked+=1
    for x in range(1<<b):
        k=syndrome(x)
        closest=x if k==0 else x^(1<<(k-1))
        within=[c for c in centers if (x^c).bit_count()<=1]
        require(within==[closest])
        nearest[b+(x^closest).bit_count()]+=1
    require(nearest=={7:16,8:112})
    print("SHA-256 proof/root checks",checked)
    print("Shortest proof length distribution",dict(sorted(nearest.items())))
    print("Example request positions 1, 2, 4 have syndrome",syndrome(11),
          "and nearest layout positions 1, 2, 4, 7")


def shapes(indices, ordered):
    """Enumerate internal leaf sets. Unordered siblings use a fixed tie break."""
    if len(indices)==1:
        yield ()
        return
    mask=sum(1<<i for i in indices)
    if ordered:
        parts=((indices[:k],indices[k:]) for k in range(1,len(indices)))
    else:
        # Put the smallest leaf on the left to count each unordered pair once.
        def splits():
            for bits in range((1<<(len(indices)-1))-1):
                left=(indices[0],)+tuple(i for k,i in enumerate(indices[1:]) if bits>>k&1)
                yield left,tuple(i for i in indices if i not in left)
        parts=splits()
    for left,right in parts:
        for a in shapes(left,ordered):
            for b in shapes(right,ordered):
                yield a+b+(mask,)


def census(b,ordered):
    gaps=[hidden(b,x) for x in range(1<<b)]
    worst=Counter()
    for internal in shapes(tuple(range(4*b)),ordered):
        # A full binary forest with d leaves and I internal nodes has d-I roots.
        cost=[2*b-sum((v&mask)==v for v in internal) for mask in gaps]
        worst[max(cost)]+=1
        if ordered:
            word=sum((6<<(4*i) in internal)<<i for i in range(b))
            require(all(k>=b+(x^word).bit_count() for x,k in enumerate(cost)))
    require(min(worst)==(2*b if ordered else b+1))
    print("Ordered" if ordered else "Free order",b,"blocks, trees",sum(worst.values()),
          "best single-tree worst case",min(worst))
    return sum(worst.values())


def compare_orders():
    for b in range(1,9):
        t,u = reordered(b,0),reordered(b,1)
        require(leaves(t)==leaves(u) and sorted(leaves(t))==list(range(4*b)))
        for x in range(1<<b):
            a,c=(components(tree,hidden(b,x))[0] for tree in (t,u))
            require(min(a,c)<=b and max(a,c)<=b+1)
    print("Two layouts on one revised order checked through 8 blocks")


def universal():
    # Contrast the restricted family with all nonempty requests on eight leaves.
    trees=list(shapes(tuple(range(8)),True))
    worst=[]
    for t in trees:
        scores=[x.bit_count()-sum(x&s==s for s in t) for x in range(255)]
        require(scores[0b01010101]==4)
        worst.append(max(scores))
    require(min(worst)==4)
    print("All-subset comparison",len(trees)*255,"cases, optimal worst case",min(worst))


if __name__=="__main__":
    hamming_lab()
    compare_orders()
    require(census(2,True)==429)
    require(census(3,True)==58786)
    require(census(2,False)==135135)
    universal()
