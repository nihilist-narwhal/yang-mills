"""Wilson bridge variance, via independent radial and time quadratures."""
from math import exp, log, pi, sinh, sqrt
import numpy as np
from scipy.special import ive, roots_legendre

def gauss(n, lo=0., hi=1.):
    x,w = roots_legendre(n)
    return lo+(x+1)*(hi-lo)/2, w*(hi-lo)/2

def gaussian(h):
    # h = a*omega. Set beta=1 by scaling all coordinates.
    r = exp(-h)
    var = 1/(2*sinh(h))
    b = var*(1+r)
    s,w = gauss(100)
    zvar = var*((1-s)**2+s*s+2*s*(1-s)*r)+s*(1-s)
    direct = w@(1/zvar)
    J = w@(1/(s*(1-s)+b*((1-s)**2+s*s)))
    assert abs(direct/(2*h)-1) < 1e-12 and J <= direct
    return b,J/2,direct/2

def radial(beta,s,n):
    # Focus nodes in bridge standard deviations about radius one.
    width = sqrt(s*(1-s)/beta)
    u,w = gauss(n,max(-1/width,-12.),12.)
    r = 1 + u*width
    a,b = beta*r/s,beta*r/(1-s)
    # The two S^3 partition functions are 2 I1(v)/v.
    # Their exp(v) factors complete the square about r=1.
    i1 = ive(1,b)
    prob = w*np.exp(-u*u/2)*r**3*(ive(1,a)/a)*(i1/b)
    prob /= prob.sum()
    D,E = [],[]
    for j in (1,2):
        q = ive(j+1,b)/i1
        dq = ive(j+2,b)/i1 + (j/b-ive(2,b)/i1)*q
        D.append(prob@(q*q))
        E.append(prob@(((beta/(1-s))*dq)**2+j*(j+2)*(q/r)**2)/beta)
    return np.array(D),np.array(E)

def test(beta,n):
    s,w = gauss(n//2)
    D,E = np.array([radial(beta,t,n) for t in s]).transpose(1,2,0)
    r = ive(np.array([2,3]),beta)/ive(1,beta)
    assert np.max(abs(E@w - (1-r*r))) < 2e-10
    # unit-normalized three-loop test f of cut.md
    V = D[0]**10 * (.25+.75*D[1])
    speed = V*(10*E[0]/D[0]+.75*E[1]/(.25+.75*D[1]))
    left = r[0]**20*(.25+.75*r[1]**2)
    assert abs(speed@w-(1-left)) < 2e-10
    assert abs((speed/V)@w+log(left)) < 2e-10
    return np.array([left, speed@w, (speed/V)@w])

def periodic(h,L,j,b,delta,order):
    # Fixed site at 0 or time difference at 0 and -delta.
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 55
        return periodic_decimal(Decimal(str(h)),L,j,b,delta,order)

def periodic_decimal(h,L,j,b,delta,order):
    def cosh(t):
        return (t.exp()+(-t).exp())/2
    def sinh(t):
        return (t.exp()-(-t).exp())/2
    def c(u):
        return cosh((L-abs(u))*h)/cosh(L*h)
    def prediction(x,y):
        z = c(x+y)
        u,v = c(x),c(y)
        if order:
            u -= c(x+delta)
            v -= c(y-delta)
        if order==2:
            u += c(x+2*delta)-c(x+delta)
            v += c(y-2*delta)-c(y-delta)
        return (u+v)**2/(2*(1+z))+(u-v)**2/(2*(1-z))
    k = L-j
    mid = prediction(j+b,k)
    near = prediction(j,k)-mid
    far = prediction(j+b,k-b)-mid
    if order==1:
        expected = (cosh((j+b)*h+delta*h/2)/cosh(k*h-delta*h/2))**2
    elif order==2:
        expected = (sinh((j+b+delta)*h)/sinh((k-delta)*h))**2
    else:
        expected = (sinh((j+b)*h)/sinh(k*h))**2
    assert near>0 and far>=0
    assert abs(far/near-expected) < 1e-25
    return far/near

if __name__=='__main__':
    print("Gaussian: a*omega, beta*C_pair, bound*a, direct*a")
    for h in (1.,.1,.01,.001,.0001):
        b,g,d = gaussian(h)
        print(f"{h:8g} {b:13.6f} {g:14.9g} {d:14.9g}")
    assert abs(g/d-pi/4)<1e-4
    print("SU(2): beta, V(0), integrated energy/beta, log loss")
    for beta in (8,32,128,512):
        low = test(beta,128)
        high = test(beta,192)
        assert max(abs(low-high)) < 1e-10
        print(f"{beta:4d}",*(f"{x:13.9f}" for x in high))
    print("Periodic: omega*L, far/near field, first difference, second difference")
    for h in (.1,.025,.005,.001,.0001):
        ratios = [periodic(h,40,4,3,2,i) for i in range(3)]
        print(f"{40*h:7g}",*(f"{x:13.9f}" for x in ratios))
