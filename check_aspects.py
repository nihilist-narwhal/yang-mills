"""E60. Stop-loss comparison and E55 penalties on two aspect ratios."""
import numpy as np
from scipy.special import ndtr, roots_legendre
from check_columns import stiffness, compare
from check_aligned import modes, prob


def cold(H,a,h=.5):
    # Evaluate at integer widths, including H/2.
    def sums(W):
        x=np.sin(np.pi*np.arange(H)/H)**2
        y=np.sin(np.pi*np.arange(W)/W)**2
        p=x[:,None]+y
        p[0,0]=1
        p=1/p
        p[0,0]=0
        return np.array([p.mean()/4,(p*x[:,None]).mean(),(p**2*(x*(1-x))[:,None]).mean()])
    W=int(H*a)
    if a==1:
        np.testing.assert_allclose(sums(W),modes(H,1))
    g,d,s=sums(2*W)-sums(W)
    u,w=roots_legendre(120)
    v=1-u*u
    A=(3*u*u-1)*g-(1+u*u)*d/2-u*u*s
    b=h*h+2*v
    x=np.arange(.0025,16,.005)[:,None]
    phi=np.exp(-x*x/(2*b))/np.sqrt(2*np.pi*b)
    q=v/(12*H*W)
    tail=(phi*x/b*(A+q*(3/b-x*x/b**2)))@(w/2)
    sl=(phi*(A+q*(1/b-x*x/b**2)))@(w/2)
    gain=-(2*d+s)/3
    np.testing.assert_allclose([.01*x[:,0]@tail,.01*sl.sum()],gain,atol=1e-11)
    return gain,.01*x[:,0]@np.maximum(tail,0),.01*np.maximum(sl,0).sum()


def analysis(group,H,a,beta,h=.5,step=.005):
    # shape = (3,8,25) for base, wide and doubled.
    t=np.arange(step/2,16,step)[:,None]
    n=np.arange(-24,25)/np.sqrt(a*beta)
    def kernel(m):
        z=m-t
        tail=ndtr(z/h)
        return tail,z*tail+h/np.sqrt(2*np.pi)*np.exp(-.5*(z/h)**2)
    td,sd=kernel(n)
    tm,sm=kernel(n*np.sqrt(2))
    def point(q):
        m,d,c=q
        p,r=prob(m),prob(d)
        dt=td@r-tm@p
        ds=sd@r-sm@p
        factor=2*beta*step
        gain=(stiffness(d)/2-stiffness(m))/a
        np.testing.assert_allclose(factor*np.array([t[:,0]@dt,ds.sum()]),gain,atol=1e-9)
        tail=factor*t[:,0]@np.maximum(dt,0)
        sl=factor*np.maximum(ds,0).sum()
        assert gain<=sl+1e-8 and sl<=tail+2e-6
        y,B,ref=compare(d,c,beta,int(2*a*H),length=H,noisy=True)[:3]
        return np.array([gain,tail,sl,y,B,ref,ref-sl,B-sl,B-gain])
    mean=group.mean(1)
    jack=np.array([point((8*mean-group[:,j])/7) for j in range(8)])
    return point(mean),jack.std(0)*np.sqrt(7)


def read():
    data=np.loadtxt('aspects.txt')
    for H in (4,8,16):
        for b in (1.5,2.):
            for a in (.5,1.):
                def Q(h,w):
                    rows=data[(data[:,0]==h)&(data[:,1]==w)&(data[:,2]==b)]
                    assert rows.shape==(8,30)
                    return rows[:,5:]
                yield (H,a,b),np.array([Q(H,H*a),Q(H,2*H*a),Q(2*H,2*H*a)])


if __name__=='__main__':
    print('H a cold: gain, tail, stop-loss, conditional margin')
    for H in (4,8,16,32,128):
        for a in (.5,1.,2.):
            v=cold(H,a)
            print(H,a,*np.round([*v,1/(18*a)-v[2]],6))
    print('H a beta | gain tail SL Y B E55 E55-SL B-SL B-gain')
    for args,g in read():
        z,e=analysis(g,*args)
        fine,_=analysis(g,*args,step=.0025)
        np.testing.assert_allclose(z,fine,atol=2e-6)
        print(*args,*(f'{x:.5f}({y:.5f})' for x,y in zip(z,e)))
