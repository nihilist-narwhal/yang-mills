"""E59. Cold limit by quadrature and aligned tail tests on E57 samples."""
import numpy as np
from scipy.special import ndtr, roots_legendre


def modes(L,k):
    x=np.sin(np.pi*np.arange(L)/L)**2
    y=np.sin(np.pi*np.arange(L*k)/(L*k))**2
    p=x[:,None]+y
    p[0,0]=1
    p=1/p
    p[0,0]=0
    return np.array([p.mean()/4,(p*x[:,None]).mean(),(p**2*(x*(1-x))[:,None]).mean()])


def cold(L,h=.5):
    g,d,s=modes(L,2)-modes(L,1)
    u,w=roots_legendre(100)
    v=1-u*u
    a=(3*u*u-1)*g-(1+u*u)*d/2-u*u*s
    b=h*h+2*v
    x=np.arange(.0025,16,.005)[:,None]
    tail=(np.exp(-x*x/(2*b))/np.sqrt(2*np.pi*b)*x/b*
          (a+v/(12*L*L)*(3/b-x*x/b**2)))@(w/2)
    signed=.01*x[:,0]@tail
    np.testing.assert_allclose(signed,-(2*d+s)/3,atol=1e-11)
    return signed,.01*x[:,0]@np.maximum(tail,0)


def prob(a):
    p=np.r_[a[:0:-1],a]
    return p/p.sum()


def sample(g,h=.5,step=.01):
    # The kernel sends a charge to its Gaussian-smoothed right tail.
    beta=g[0,1]
    x=np.arange(step/2,16,step)
    m=np.arange(-20,21)/np.sqrt(beta)
    kd=ndtr((m[None,:]-x[:,None])/h)
    ks=ndtr((m[None,:]*np.sqrt(2)-x[:,None])/h)

    def values(row):
        r=row[4]
        a,b,d=map(prob,row[5:].reshape(3,-1))
        mix=(a+r*r*b)/(1+r*r)
        delta=kd@d-ks@a
        residual=kd@d-ks@mix
        def integrate(p):
            return 2*beta*step*(x@p)
        np.testing.assert_allclose(integrate(delta),beta*(m*m)@(d/2-a),atol=1e-9)
        np.testing.assert_allclose(integrate(residual),beta*(m*m)@(d/2-mix),atol=1e-9)
        return np.array([integrate(delta),integrate(np.maximum(delta,0)),
                         integrate(np.maximum(residual,0))])
    point=values(g.mean(0))
    jack=np.array([values(np.delete(g,i,0).mean(0)) for i in range(len(g))])
    return point,jack.std(0)*np.sqrt(len(g)-1)


if __name__=='__main__':
    for L in (2,3,4,8,16,32,64,128,512):
        print('cold',L,*cold(L))
    print('L beta | B1 | aligned cost | aligned residual cost')
    for f in ['parity_samples.txt','parity_repeat.txt']:
        print(f)
        data=np.loadtxt(f)
        for L,b in sorted(set(map(tuple,data[:,:2]))):
            g=data[(data[:,0]==L)&(data[:,1]==b)]
            point,err=sample(g)
            fine,_=sample(g,step=.005)
            np.testing.assert_allclose(point,fine,atol=2e-6)
            print(int(L),b,*(f'{x:.6f}({y:.6f})' for x,y in zip(point,err)))
