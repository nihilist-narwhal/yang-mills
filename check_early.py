"""Small-noise expansion and independent checks for early.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, log


def moment(*polynomials):
    # The k-th moment of a chi-square(4) variable is 2^k (k+1)!.
    value = Q(0)
    for indices in product(*(range(len(p)) for p in polynomials)):
        k = sum(indices)
        term = Q(2**k * factorial(k+1))
        for p,i in zip(polynomials,indices):
            term *= p[i]
        value += term
    return value


def cube():
    edges = [(v,v^bit) for v in range(8) for bit in (1,2,4) if not v&bit]
    counts = Counter()
    for mask in range(1,1<<len(edges)):
        degree = [0]*8
        for i,(u,v) in enumerate(edges):
            if mask&(1<<i):
                degree[u] += 1
                degree[v] += 1
        if 1 not in degree:
            counts[mask.bit_count()] += 1
    assert min(counts)==4 and counts[4]==6
    print("leafless cube sets by size",sorted(counts.items()))


if __name__=='__main__':
    A = [-Q(1,2),Q(1,8)]
    B = [Q(1,8),-Q(1,16),Q(1,192)]
    assert moment(A)==moment(B)==moment(A,B)==0
    assert moment(A,A)==Q(1,8) and moment(A,A,A)==Q(1,16)
    cube()
    print("side  V*t^4  scalar squared correlation lower bound")
    for n in (100,10**4,10**6,10**8):
        t = log(n)/n
        V,m = n**3,3*n**3
        scalar = 4*m*t**2/(8+16*t+4*m*t**2)
        print(n, V*t**4,scalar)
    assert V*t**4<.002 and scalar>.999999
