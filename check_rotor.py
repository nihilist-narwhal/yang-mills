"""Exact arithmetic certificates for E52 and the E53 purity counterexample."""
from fractions import Fraction as Q
from math import factorial, prod


def midpoint_error(power):
    # Differentiate P(x) exp(-x^2) eight times.
    p = [0]*power+[2]
    for _ in range(8):
        p = [((p[j+1]*(j+1) if j+1<len(p) else 0)-(2*p[j-1] if j else 0))
             for j in range(len(p)+1)]
    assert not any(p[::2])
    integral = sum(abs(v)*Q(factorial((j-1)//2),2) for j,v in enumerate(p) if j%2)
    # EM remainder plus the endpoint term of degree four.
    return (integral+Q(2*factorial(7),factorial((7-power)//2)))/(30*factorial(8))


def small_t():
    F = [1,Q(1,12),Q(7,480),Q(31,8064)]
    G = [(1-k)*a for k,a in enumerate(F)]
    R = [1,-Q(1,12),-Q(1,45)]
    t=Q(2,25)
    error = G+[0,0]
    for j,a in enumerate(F):
        for k,b in enumerate(R):
            error[j+k]-=a*b
    assert not any(error[:3])
    assert 1+F[1]*t-midpoint_error(1)*t**4 >= 1
    bound = sum(abs(error[j])*t**(j-3) for j in range(3,6))
    bound += t*(midpoint_error(1)+midpoint_error(3))
    assert bound<Q(7,50) and 9*Q(7,50)*t/2 < Q(1,15)
    print('EM cubic ratio error bound',float(bound))


D = 10**27
MAX = 48


def moments(q):
    # q/D is rational. Bound the trace and first moment in units of 1/D.
    z = Z = D
    s = S = 0
    low = high = step = STEP = D
    for l in range(1,MAX+1):
        step = step*q//D
        STEP = (STEP*q+D-1)//D
        low = low*step//D
        high = (high*STEP+D-1)//D
        z += (2*l+1)*low
        Z += (2*l+1)*high
        s += (2*l+1)*l*(l+1)*low
        S += (2*l+1)*l*(l+1)*high
    # Beyond 48 the term ratios are below one half for both sums.
    return s,Z+1,S+1,z


def check_interval(a,b,depth=0):
    assert depth < 26
    s,Z,_,_ = moments(a)
    _,_,S,z = moments((b*b+D-1)//D)
    if 3*(s*z-2*S*Z)>Z*z:
        return 1
    c = (a+b)//2
    return check_interval(a,c,depth+1)+check_interval(c,b,depth+1)


def rotor():
    low = 9*D//100
    high = 925*D//1000
    t = Q(high,D)
    assert t*(1+Q(2,25)+Q(2,25)**2/2)>1
    j = MAX+1
    assert 2*(2*j+1)*j*(j+1)*t**(j*(j+1)//2) < Q(1,D)
    assert 2*t**j<Q(1,2)
    _,_,S,z = moments(low)
    assert 20*S<9*z
    print('intervals certified',check_interval(low,high))


def high_temperature_purity(w,H,l):
    def coeff(t):
        factors=[Q(1,prod(range(1,2*j+2,2)))**t for j in range(l+1)]
        v=[Q(1)]+[Q(0)]*l
        for _ in range(w):
            v=[sum(v[j-i]*factors[i] for i in range(j+1)) for j in range(l+1)]
        return v[l]
    return coeff(2*H)/coeff(H)**2


if __name__=='__main__':
    small_t()
    rotor()
    for w in (3,4):
        p=[high_temperature_purity(w,4,j) for j in range(w+1)]
        assert p[-1]>p[-2]
        print('W',w,'H=4, purity limits',*(float(x) for x in p))
    a,b = (high_temperature_purity(8,4,l) for l in (6,7))
    assert b>a
    print('W=8 H=4, p6,p7 limits',float(a),float(b))
