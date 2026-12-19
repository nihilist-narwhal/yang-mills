"""Rational enclosures for E60. Only standard-library arithmetic."""
from fractions import Fraction as Q
from math import factorial, isqrt

lo=Q(3141592653589793,10**15)
hi=lo+Q(1,10**15)
scale=10**13

def down(x):
    return Q(x*scale//1,scale)

def up(x):
    return -down(-x)

def sqrt_up(x):
    return Q(isqrt(x.numerator*scale**2//x.denominator)+1,scale)

def sin_lower(t):
    # Partial sine sum through term -t^23/23!.
    return sum((-1)**j*t**(2*j+1)/factorial(2*j+1) for j in range(12))

def square(k,H):
    if k==0 or 2*k==H:
        return (Q(k!=0),)*2
    k=min(k,H-k)
    t=hi*k/H
    return down(sin_lower(lo*k/H)**2),up((sin_lower(t)+t**25/factorial(25))**2)

def sums(H,W):
    g,d,s=[Q(0)]*3
    G,D,S=[Q(0)]*3
    ys=[square(k,W) for k in range(W)]
    for i in range(H):
        x,X=square(i,H)
        for y,Y in ys:
            if x+y==0:
                continue
            p,P=1/(X+Y),1/(x+y)
            g+=down(p/4)
            G+=up(P/4)
            d+=down(x*p)
            D+=up(X*P)
            s+=down(x*(1-X)*p*p)
            S+=up(X*(1-x)*P*P)
    return [(a/(H*W),b/(H*W)) for a,b in [(g,G),(d,D),(s,S)]]

def finite(H):
    W=H//2
    # delta = square minus tall
    ((g,G),(d,D),(s,S))=[(x-Y,X-y) for (x,X),(y,Y) in zip(sums(H,H),sums(H,W))]
    assert g>0 and D<0 and S<0
    gain=-(2*d+s)/3
    p=max(Q(0),G+D/2)
    slope=3*g-D/2-S
    cost=gain+2*p*sqrt_up(p/slope)/3+Q(1,48*H*W)
    print(H, float(gain),float(cost))
    assert cost<(Q(63,1000) if H<8 else Q(50,1000))

def exp_lower(t):
    return sum(t**j/factorial(j) for j in range(32))

def large():
    bound=Q(0)
    for j,n,k in [(1,313,166),(2,620,93),(3,916,73),(4,1196,66),(5,1457,64)]:
        z=sin_lower(lo*j/32)
        # Alternating asinh series through the negative term in z^11.
        a=sum((-1)**i*Q(factorial(2*i),4**i*factorial(i)**2*(2*i+1))*z**(2*i+1) for i in range(6))
        assert 32*a>Q(n,100)
        assert 2*hi*j/1024+1/(64*z)<Q(k,1000)
        t=1/exp_lower(Q(n,100))
        bound+=Q(k,1000)*2*t/(1-t*t)+t*(1+t*t)/(1-t*t)**2
    r=1/exp_lower(Q(176,100))
    bound+=Q(13,10)*r**6/(1-r)
    assert 2*bound/3<Q(41,1000)
    assert Q(1,24)>1/(4*Q(114,10))+Q(51,100)*r**2/(2*(1-r))
    assert Q(1,24)+Q(1,12*32**2)-1/(2*hi*Q(1005,1000)*Q(116,10))<Q(285,10000)
    assert (1-(hi/32)**2)/(1+(hi/32)**2)/Q(116,10)>Q(84,1000)
    G=Q(285,10000)
    out=Q(41,1000)+2*G*sqrt_up(G/(3*G+Q(84,1000)))/3+Q(1,48*512)
    print('H >= 32', float(2*bound/3),float(out))
    assert out<Q(49,1000)

if __name__=='__main__':
    for h in range(4,32,2):
        finite(h)
    large()
