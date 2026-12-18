"""Certified O(3) 2x2 twist ratios. Python standard library only."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod


@lru_cache(None)
def sphere(i, j):
    # E[X^(2i) Y^(2j)] on S^2.
    def odd(k):
        return prod(range(1, 2*k+1, 2))
    return Q(odd(i)*odd(j), odd(i+j+1))


def enclose(beta, n=18):
    # Each black-site integral F(v) is a positive series with v in [0,4].
    coeff = [(4*beta**2)**k / factorial(2*k+1) for k in range(n+2)]
    ratio = 16*beta**2 / ((2*n+4)*(2*n+5))
    assert ratio < 1
    tail = 4**(n+1)*coeff[-1]/(1-ratio)
    upper = sum(4**j*a for j, a in enumerate(coeff[:-1]))+tail
    error = 2*upper*tail

    double = defaultdict(Q)
    single = defaultdict(Q)
    for k, a in enumerate(coeff[:-1]):
        for i in range(k+1):
            j = k-i
            double[i, j] += a*comb(k, i)
            # (1+x^2+2xy)^k. i powers of 2xy, b powers of x^2.
            for b in range(j+1):
                single[2*b+i, i] += a*comb(k, i)*2**i*comb(j, b)
    num = sum(c*d*sphere(i, l)*sphere(j, k)
              for (i, j), c in double.items() for (k, l), d in double.items())
    den = sum(c*d/((i+l+1)*(j+k+1))
              for (i, j), c in single.items() for (k, l), d in single.items()
              if (i+l) % 2 == (j+k) % 2 == 0)
    if beta == Q(1, 2):
        assert den+error < Q(157, 100)
        assert num+error < 1+Q(2,9)+Q(22,1000)
    return num/(den+error), (num+error)/den


if __name__ == '__main__':
    for b in ('0.5', '0.8', '1', '1.5', '2'):
        lo, hi = enclose(Q(b))
        d = 10**10
        lower, upper = int(lo*d), int(hi*d)+1
        assert upper-lower == 1
        print(b, f"({lower}/{d}, {upper}/{d})")



def walk_bound(L, n=96):
    """Odd horizontal winding, any vertical winding, t=1/6."""
    total = Q(0)
    for k in range(L, n+1):
        walks = 0
        for x in range(L, k+1, 2*L):
            for y in range(0, k-x+1, L):
                if (k+x+y) % 2 == 0:
                    # Along x+y and x-y, signs are independent.
                    walks += (4 if y else 2)*comb(k, (k+x+y)//2)*comb(k, (k+x-y)//2)
        total += Q(L*L*walks, 2*k*6**k)
    return total + Q(3*L*L, 2*(n+1))*Q(2, 3)**(n+1)


def cost(L, s, s2):
    assert 4*s2 < 1
    loss = 12*L*Q(1, 6)**L*s + 16*s*s
    twice_upper = 8*s2/(1-4*s2)
    return (loss+twice_upper)/(4*L*Q(3, 25)**L)


if __name__ == '__main__':
    s4 = walk_bound(4)
    assert 4*s4/(1-4*s4) < Q(3, 100)
    assert (Q(8,9)-4*Q(22,1000))/Q(157,100) > Q(1,2)
    for L in range(3, 8):
        value = cost(L,walk_bound(L),walk_bound(2*L))
        assert value < 1
        print('L', L, 'normalized cost upper', float(value))
    a = Q(27,100)
    assert (2-a)**2 < 3 and 1/(1-a**16) < Q(101,100)
    def coarse(L):
        return Q(101,100)*L*a**L
    assert cost(8, coarse(8), coarse(16)) < 1
    assert (Q(9,8)*a**2 < Q(3,25) and a/6 < Q(3,25))
    print('L >= 8 geometric cost at 8',float(cost(8, coarse(8),coarse(16))))
