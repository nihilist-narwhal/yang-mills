"""Finite checks for sparse.md. No Wilson ensemble is sampled."""
from math import cos, sin, sqrt, pi, exp, log
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from check_noise_loops import mult

def split():
    sigma = .3
    c = .006
    lo,hi = 1-c,1
    def normal(y,q):
        return exp(-.5*((y-q)/sigma)**2)/(sqrt(2*pi)*sigma)
    def common(y):
        return .99*min(normal(y,lo),normal(y,hi))
    p = 1-.99*2*ndtr(-c/(2*sigma))
    def integrate(f):
        mid = (lo+hi)/2
        return sum(quad(f,a,b,epsabs=1e-13,epsrel=1e-12)[0]
                   for a,b in [(-np.inf,mid),(mid,np.inf)])
    assert abs(integrate(common)-(1-p))<1e-12
    for q in np.linspace(lo,hi,7):
        def residual(y):
            return (normal(y,q)-common(y))/p
        assert abs(integrate(residual)-1)<1e-12
        assert abs(integrate(lambda y:y*(common(y)+p*residual(y)))-q)<1e-12
        def info(y):
            f = normal(y,q)
            return 0 if f==0 else (((y-q)/sigma**2)**2*f/p)*(f/(f-common(y)))
        assert integrate(info) <= 1.00001/(p*.01*sigma**2)
    print('Gaussian split, mass, mean and Fisher checks, p = %.6g'%p)

def quat(rng,m,eps):
    u = rng.normal(size=(m,3))
    u /= np.linalg.norm(u,axis=-1)[:,None]
    return np.column_stack((np.full(m,cos(eps)),sin(eps)*u))

def mismatch():
    rng = np.random.default_rng(8117)
    theta = 1.1
    for n in (32,128,512,2048):
        eps = log(n)**-.5
        c,s = cos(eps),sin(eps)
        t = (1-c**4-s**4/3)/3
        predicted = 16*n**3*t*t*sin(theta/n)**2
        m = 60000
        u,v = [mult(quat(rng,m,eps),quat(rng,m,eps)) for _ in range(2)]
        a = np.broadcast_to([cos(theta/n),sin(theta/n),0.,0.],(m,4))
        twist = mult(mult(a,v),a*[1,-1,-1,-1])
        delta = mult(u,v)[:,0]-mult(u,twist)[:,0]
        measured = 2*n**3*np.mean(delta**2)
        assert abs(measured/predicted-1)<.03
        print('N %4d shared-frame cost exact %.4f sampled %.4f'%(n,predicted,measured))

def masks():
    # Spatial directed links and the 21 distinct supports per vertex.
    rng = np.random.default_rng(323)
    n = 24
    x = np.arange(n**3).reshape((n,)*3)
    step = {(i,d):np.roll(x,-d,axis=i).ravel() for i in range(3) for d in (-1,1)}
    def route(a,i,j,d):
        b = step[i,1][a]
        y,z = (a,b) if d==1 else (step[j,-1][a],step[j,-1][b])
        return [(y,j),(step[j,d][a],i),(z,j)]
    def supports(a,i):
        turns = [route(a,i,j,d) for j in range(3) if j!=i for d in (-1,1)]
        for j in range(i+1,3):
            yield [(a,i)]+route(a,i,j,1)
        for k,path in enumerate(turns):
            for other in turns[:k]:
                yield path+other
    for p in (.0005,.001,.002):
        worst = used = 0
        for _ in range(12):
            # Choose only the active sensors.
            ids = rng.binomial(21*n**3,p)
            select = rng.choice(21*n**3,ids,replace=False)
            graph = {}
            for index in select:
                a,slot = divmod(int(index),21)
                paths = [path for i in range(3) for path in supports(a,i)]
                assert len(paths)==21
                for u,i in paths[slot]:
                    v = step[i,1][u]
                    graph.setdefault(u,[]).append((v,int(i==0)))
                    graph.setdefault(v,[]).append((u,-int(i==0)))
            used += len(select)
            lift = {}
            for start in graph:
                if start in lift:
                    continue
                lift[start] = 0
                stack = [start]
                size = 0
                while stack:
                    u = stack.pop()
                    size += 1
                    for v,d in graph[u]:
                        if v not in lift:
                            stack.append(v)
                            lift[v] = lift[u]+d
                        assert lift[v]==lift[u]+d, 'winding component'
                worst = max(worst,size)
        print('p %.4f sensors %4d largest component %d vertices, all flat lifts consistent' %
              (p,used,worst))

def dispersed():
    # Enumerate sign shares, and verify independence for every proper subset.
    from itertools import product, combinations
    for k in range(2,9):
        u = np.array(list(product((-1,1),repeat=k)))
        b = np.prod(u,axis=1)
        for r in range(1,k):
            for ix in combinations(range(k),r):
                assert np.dot(b,np.prod(u[:,ix],axis=1))==0
        assert np.array_equal(np.prod(u,axis=1),b)
    print('parity checks passed through k = 8')
    # Conditional on b each far pair has means (1-d*(1+u),1-d*(1+b*u)).
    # The signed product about 1-d has mean d^2*b.
    sigma = .4
    for n in (32,128,512):
        d = 1/log(n)**2
        m = (n//4)**3//2
        risk = (sigma**4+2*sigma*sigma*d*d)/(m*d**4)
        print('remote-pair test N %d, Chebyshev error <= %.5f'%(n,min(1,risk)))

if __name__=='__main__':
    split()
    mismatch()
    masks()
    dispersed()
