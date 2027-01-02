# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact rational checks of the mismatch-only separable repair bounds."""
from fractions import Fraction as F
from itertools import permutations
from math import comb, prod

def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(total - first, parts - 1):
            yield (first, *tail)


def isotropic_boundary(d, k):
    """Build its occupation ensemble using uniform integer compositions."""
    occupation = tuple(compositions(k-1, d))
    size = comb(k+d-2, d-1)
    norm = k*(k+d-1)*size
    assert len(occupation) == size
    diag = sum((n[0]+1)**2 for n in occupation) / F(norm)
    coh = sum((n[0]+1)*(n[1]+1) for n in occupation) / F(norm)
    mismatch = sum((n[0]+1)*n[1] for n in occupation) / F(norm)
    assert diag+(d-1)*mismatch == F(1,d)
    assert diag == coh+mismatch
    assert coh-mismatch == F(1,d*k)
    # The partial transpose block on |01>, |10| has eigenvalue t+Δ−c.
    assert mismatch+F(1,d*k)-coh == 0
    assert mismatch+F(99,100*d*k)-coh < 0


def concentrated_boundary(d, k):
    """Check the paper's occupation matrices and their population costs."""
    sigma = F(1, d*k*(k+d-1))
    vectors = [tuple(k if i == j else 1 for i in range(d)) for j in range(d)]
    matrix = [[sigma*sum(v[i]*v[j] for v in vectors) for j in range(d)]
              for i in range(d)]
    populations = {(i,j): sigma*(k-1)*vectors[j][i]**2
                   for i in range(d) for j in range(d) if i != j}
    for (i,j), mismatch in populations.items():
        assert matrix[i][j]-mismatch == F(1,d*k)
        assert matrix[i][i]+sum(populations[i,a] for a in range(d) if a != i) == F(1,d)
    assert sum(matrix[i][i] for i in range(d))+sum(populations.values()) == 1
    assert sum(matrix[i][j]-value for (i,j), value in populations.items()) == F(d-1,k)


def cycle_products(table, p):
    d = len(p)
    for count in range(2, d+1):
        for cycle in permutations(range(d), count):
            if cycle[0] != min(cycle):
                continue
            yield prod(table[i,j]/p[i] for i,j in zip(cycle, cycle[1:]+cycle[:1]))


def verify_qutrit(name, pairs, k, eta_lower, amplitudes=(1,1,1)):
    p = tuple(F(value)**2 for value in amplitudes)
    table = {(i,j): F(value)*p[i] for (i,j),value in pairs.items()}
    row = [p[i]+sum(table[i,j] for j in range(3) if i!=j) for i in range(3)]
    assert min(cycle_products(table, p))<1
    ordinary = {edge: value+row[edge[0]]/k for edge,value in table.items()}
    filter_sum = sum(row[i]/p[i] for i in range(3))
    ppt = {edge: value+eta_lower*(row[edge[0]]+
            filter_sum*amplitudes[edge[0]]*amplitudes[edge[1]]/3)
           for edge,value in table.items()}
    forward = ((0,1),(1,2),(2,0))
    assert prod(table[i,j]/p[i] for i,j in forward) < 1
    assert all(table[i,j]*table[j,i]>=p[i]*p[j] for i,j in forward)
    targeted = dict(table)
    for edge in forward:
        targeted[edge] = ppt[edge]
    balanced_target = dict(table)
    equal_weight = all(value == p[0] for value in p)
    if equal_weight:
        for edge in forward:
            balanced_target[edge] += eta_lower*(row[edge[0]] + filter_sum*p[0]/3)
        assert min(cycle_products(balanced_target,p)) >= 1
        assert sum(balanced_target.values())-sum(table.values()) == 2*eta_lower*sum(row)
    assert min(cycle_products(targeted,p)) >= 1
    assert min(cycle_products(ordinary,p))>=1
    assert min(cycle_products(ppt,p))>=1
    print(f"{name}: cycle minima original={float(min(cycle_products(table,p))):.9f}, "
          f"ordinary={float(min(cycle_products(ordinary,p))):.9f}, "
          f"PPT using smaller rational coefficient={float(min(cycle_products(ppt,p))):.9f}")


def jacobi(n, alpha, beta, x):
    return sum(comb(n+alpha,j)*comb(n+beta,n-j)*(x-1)**(n-j)*(x+1)**j
               for j in range(n+1))/2**n


def third_receiver_instance():
    """Generate the previous finite-PPT three-receiver example from its moments."""
    from math import factorial
    m = {(0,0):1024,(1,0):1,(0,1):16,(2,0):16,(1,1):2,(0,2):1,
         (3,0):1024,(2,1):1,(1,2):16,(0,3):1024}
    for deg,scale in ((4,2**17),(5,2**41)):
        for a in range(deg+1):
            m[a,deg-a] = scale*sum(t**(2*(deg-a)) for t in range(1,deg+2))
    epsilon = F(1,10**10)
    moment = {}
    for i in range(3):
        for j in range(3):
            result = F(0)
            for n in compositions(2,3):
                q = tuple(n[l]+(l==j)-(l==i) for l in range(3))
                result += (factorial(2)//prod(factorial(y) for y in n)
                           * epsilon**(q[1]+q[2]) * m[q[1]+1,q[2]+1])
            moment[i,j]=result
    mass=moment[0,0]
    assert mass==moment[1,1]==moment[2,2]
    return {edge:value/mass for edge,value in moment.items() if edge[0]!=edge[1]}


if __name__ == "__main__":
    for d,k in ((2,2),(3,2),(3,3),(3,5),(4,2),(4,7),(5,3),(6,9)):
        isotropic_boundary(d,k)
        concentrated_boundary(d,k)
    print("Exact isotropic and concentrated occupation saturation in eight dimension/receiver pairs.")
    # k=2 eta=(-3+2 sqrt(6))/5 >379/1000.
    assert (F(3)+5*F(379,1000))**2 < 24
    verify_qutrit("Two-receiver rational example",
        {(0,1):"1/15", (1,2):"23/40", (2,0):"108/5",
         (0,2):"1/15", (1,0):"513/20", (2,1):"23/5"}, 2, F(379,1000))
    verify_qutrit("Same rational example after Alice filtering",
        {(0,1):"1/15", (1,2):"23/40", (2,0):"108/5",
         (0,2):"1/15", (1,0):"513/20", (2,1):"23/5"}, 2, F(379,1000), (1,2,3))
    water_level = 1/(F(23,40)*F(108,5))
    assert F(1,15)<water_level<F(23,40)<F(108,5)
    assert water_level == F(50,621)
    assert (water_level-F(1,15))/F(6667,120) == F(344,1380069)
    print("Exact qutrit water-filling cost = 344/1380069 after normalization.")
    # k=3 eta=sqrt(5)-2 >59/250.
    assert (2+F(59,250))**2 < 5
    verify_qutrit("Three-receiver moment example",third_receiver_instance(),3,F(59,250))
    # For qutrit k=7, an exact sign change puts the largest Jacobi root > 13/17.
    assert jacobi(4,1,1,F(13,17))<0<jacobi(4,1,1,F(1))
    print("Exact Jacobi sign proves aggregate qutrit PPT repair < ordinary bound at k=7.")
