"""Independent finite cochain, one-plaquette, and observation checks."""
from itertools import product, combinations
from math import asinh, exp, log, pi, sin, sqrt
import numpy as np
from scipy.special import roots_legendre, ive
from scipy.linalg import eigvalsh


def spatial(n):
    points = list(product(range(n+1),repeat=3))
    lookup = {x:i for i,x in enumerate(points)}
    def shift(x,i):
        y = list(x)
        y[i] += 1
        return tuple(y)
    edges = [(x,i) for x in points for i in range(3) if x[i]<n]
    eidx = {e:i for i,e in enumerate(edges)}
    faces = [(x,i,j) for x in points for i,j in combinations(range(3),2)
             if max(x[i],x[j])<n]
    d = np.zeros((len(edges),len(points)))
    curl = np.zeros((len(faces),len(edges)))
    off_tree = []
    for k,(x,i) in enumerate(edges):
        d[k,lookup[x]] = -1
        d[k,lookup[shift(x,i)]] = 1
        if any(x[i+1:]):
            off_tree.append(k)
    for k,(x,i,j) in enumerate(faces):
        curl[k,eidx[x,i]] = curl[k,eidx[shift(x,i),j]] = 1
        curl[k,eidx[x,j]] = curl[k,eidx[shift(x,j),i]] = -1
    assert not (curl@d).any()
    rank = len(edges)-len(points)+1
    assert rank==len(off_tree)
    C = curl[:,off_tree]
    G = d[:,1:]
    B = G[off_tree,:]
    # Electric metric after integrating the temporal links.
    metric = np.eye(rank)-B@np.linalg.solve(G.T@G,B.T)
    computed = eigvalsh(C.T@C, metric)
    expected = []
    for x in points:
        multiplicity = max(0,sum(j>0 for j in x)-1)
        expected += [sum(4*sin(pi*j/(2*n+2))**2 for j in x)]*multiplicity
    assert np.max(abs(computed-np.sort(expected))) < 2e-11
    return rank,4*asinh(sqrt(computed[0])/2)


def square(beta,n):
    # Character expansion on a single spatial square.
    theta = pi*np.arange(1,n+1)/(n+1)
    U = sqrt(2/(n+1))*np.sin(np.outer(theta,np.arange(1,n+1)))
    r = ive(np.arange(1,n+1),beta)/ive(1,beta)
    S = np.exp(beta*(np.cos(theta)-1)/2)[:,None]*U*r**2
    v = np.linalg.eigvalsh(S@S.T)
    return -log(v[-2]/v[-1])


def observation(h):
    # beta=1, stationary Gaussian variance v, unit step correlation r.
    r = exp(-h)
    v = 1/(2*np.sinh(h))
    def hazard(t):
        plus = v*(1+r)/(1+2*t*v*(1+r))
        residual = (plus+v*(-np.expm1(-h)))/2
        return plus**2/residual
    x,w = roots_legendre(180)
    length = np.log1p(1/h)
    t = h*np.expm1((1+x)*length/2)
    cost = (w*(h+t))@hazard(t)*length/2
    expected = -np.log(-np.expm1(-h))
    assert abs(cost-expected)<2e-10
    return cost


if __name__=='__main__':
    print("box side, transverse modes checked, gap, side*gap")
    for n in range(1,7):
        count,gap = spatial(n)
        print(n,count,f"{gap:.9f}",f"{n*gap:.9f}")
    limit = 4*asinh(1)
    print("square, beta, gap, Gaussian limit minus gap")
    for beta in (8,32,128,512,2048):
        a,b = square(beta,240),square(beta,320)
        assert abs(a-b)<1e-9
        print(beta,f"{b:.9f}",f"{limit-b:.9f}")
    print("Gaussian energy, integrated observation cost")
    for h in (1,.1,.01,.001,.00001,.00000001):
        print(h,f"{observation(h):.9f}")
