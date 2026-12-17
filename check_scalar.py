"""Exact checks for scalar.md and nested.md. No continuum simulation."""
from fractions import Fraction as Q
from itertools import product


def mul(x,y):
    a,b,c,d = x
    e,f,g,h = y
    return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)


def power(x,n):
    out = (1,0,0,1)
    while n:
        if n&1:
            out = mul(out,x)
        n //= 2
        x = mul(x,x)
    return out


def reflection():
    # A reflection-positive toy ring. Use a field so odd products
    # don't vanish. A parent occupies sites -4,...,4 about zero.
    T = (3,1,1,2)
    T36 = power(T,36)
    Z = T36[0]+T36[3]
    # Common denominator Z of the centered indicator is omitted.
    D = (T36[3],-T36[0])
    entries = [(T[0]*D[0]**j,T[1]*D[0]**j,
                T[2]*D[1]**j,T[3]*D[1]**j) for j in range(3)]

    def block(orders):
        A = (1,0,0,1)
        for j in orders:
            A = mul(A,entries[j])
        return A

    def replicated(orders):
        turn = mul(block(orders),block(orders[::-1]))
        M = power(turn,18//len(orders))
        return M[0]+M[3]

    child = {k:replicated(k) for k in product(range(3),repeat=3)}
    assert min(child.values())>=0
    # Pin at time 18, fourteen edges up to site -4 and thirteen
    # after the block's last transfer (from 4 to 5).
    start,end = power(T,14),power(T,13)
    count = 0
    for orders in product(range(3),repeat=9):
        whole = replicated(orders)
        assert 0<=whole and whole**3 <= (child[orders[:3]]*
              child[orders[3:6]]*child[orders[6:]])
        pinned = mul(mul(start,block(orders)),end)
        absolute = abs(pinned[0])+abs(pinned[3])
        # E_pin |E[product | pin]| <= fourth root of replication.
        assert absolute**4 <= whole*Z**3
        count += 1
    print('integer ring tests, parent/child and pin inequalities:',count)


def scales():
    # Only powers of a are checked here. o(1) terms are not finite-a
    # error bars. All decimal exponents are converted to exact rationals.
    alpha,gamma,t,eta = map(Q,('0.32','0.30','0.995','0.005'))
    u = 2*t-3*alpha-eta
    M = -3+3*alpha
    assert (u,M+u+alpha*(3+gamma),M+2*u)==tuple(
        map(Q,('1.025','0.041','0.010')))
    print('single-scale margins:',u,M+u+alpha*(3+gamma),M+2*u)
    for eps in (Q(1,5),Q(1,10),Q(1,100),Q(1,1000)):
        J = int(2/eps)+1
        d = Q(1,2*J)
        assert d<eps/4
        u = Q(3,2)+3*eps/2
        assert u-3*d>0
        for j in range(2,J+1):
            alpha = j*d
            assert u-3*alpha+3*(alpha-d)>0
            assert -3*alpha+6*(alpha-d)+4*d>0
            assert -3*alpha+2*u-4*d>0
        assert u-Q(3,2)>0 and 2*u-3-4*d>0
        print('epsilon, levels, top margins:',eps,J,u-Q(3,2),2*u-3-4*d)


if __name__=='__main__':
    reflection()
    scales()
