"""Dimension and conditioning controls for blocks.md, no Wilson simulation."""
from itertools import product
from math import pi
import numpy as np
from scipy.fft import dctn
from scipy.linalg import eigvalsh
from check_tensor import cov, dense


def parallel_faces(n, points, fixed):
    """Compute all 01 covariances by four cosine transforms and images."""
    length = n-int(fixed)
    k = np.arange(length+1)
    lam = 4*np.sin(k*pi/(2*length))**2
    pair = lam[:,None]+lam[None,:]
    top = pair[:,:,None,None]
    denom = top+pair[None,None,:,:]
    symbol = np.divide(top,denom,out=np.zeros_like(denom),where=denom!=0)
    for j in range(4):
        symbol[(slice(None),)*j+(-1,)] = 0.
        if (j<2)!=fixed:
            symbol[(slice(None),)*j+(0,)] = 0.
    kernel = dctn(symbol,type=1)/(2*length)**4
    out = np.zeros((len(points),len(points)))
    for reflected in product((0,1),repeat=4):
        indices = []
        sign = 1
        for j,b in enumerate(reflected):
            edge = j<2
            x = points[:,j]
            if b:
                z = x[:,None]+x[None,:]+1-int(fixed)+int(edge)
                if edge!=fixed:
                    sign *= -1
            else:
                z = x[:,None]-x[None,:]
            indices.append(np.abs((z+length)%(2*length)-length))
        out += sign*kernel[tuple(indices)]
    return out


def color_chi(s):
    # Haar-average the symmetric powers. Remove the zero-integral
    # linear character before quadrature for small correlations.
    nodes,w = np.polynomial.legendre.leggauss(80)
    c = np.cos((nodes+1)*pi/2)
    ldet = -np.log1p(-s).sum()-np.log1p(s[None,:]**2-2*c[:,None]*s).sum(axis=1)
    return np.dot(w*(1-c)/2,np.expm1(ldet)-(1+2*c)*s.sum())


def block_check():
    for n in (3,4):
        points = np.array([(0,0,1,1),(1,1,1,1)])
        for fixed in (False,True):
            d = dense(n,list(map(tuple,points)),fixed)
            assert np.max(abs(parallel_faces(n,points,fixed)-d))<2e-12
    for u in (.005,.1,.35):
        assert abs(color_chi(np.array([u]))-u*u/(1-u*u))<1e-13
    print('side k count  HS^2      singlet chi^2   scaled HS^2   scaled chi^2')
    for n,k in ((8,2),(12,2),(16,2),(24,2),(32,2),(12,3),(16,4),(20,5),(24,6)):
        pts = np.array(list(product(range(k-1),range(k-1),range(k),range(k))))+(n-k)//2
        a,b = [parallel_faces(n,pts,fixed) for fixed in (False,True)]
        for fixed,mat in [(False,a),(True,b)]:
            assert abs(mat[0,-1]-cov(n,pts[0],pts[-1],fixed))<1e-11
        s = eigvalsh(a-b,a)
        assert min(s)>-1e-12 and max(s)<1
        s = np.maximum(s,0)
        hs = s.sum()
        chi = color_chi(s)
        quadratic = (hs**2+(s*s).sum())/2
        assert 0<quadratic<=chi+1e-14 and chi<=2*(3*hs)**2 and 3*hs<.5
        print('%3d %2d %4d  %.6g  %.6g   %.6g   %.6g' %
              (n,k,len(pts),hs,chi,hs*(n/k)**4,chi*(n/k)**8))


def history_check():
    # A chain of 3-color Gaussians, edge correlation r. Overlapping
    # local invariant quadratic tilts keep the chain Gaussian and Markov.
    r = .16
    idx = np.arange(12)
    c = r**np.abs(idx[:,None]-idx[None,:])
    q = np.linalg.inv(c)
    for i in range(11):
        v = np.eye(12)[i] + (-1)**i*np.eye(12)[i+1]
        q += .025*np.outer(v,v)
    covar = np.linalg.inv(q)
    norm = np.sqrt(np.diag(covar))
    corr = covar/np.outer(norm,norm)
    path = np.prod(np.diag(corr,1)**2)
    assert abs(path/corr[0,-1]**2-1)<1e-11
    print('conditioned chain, squared endpoint correlation %.8g, product %.8g' %
          (corr[0,-1]**2,path))
    # Uniformly small perturbations need not preserve an exact square:
    # a bounded even interaction couples perpendicular vectors.
    x,w = np.polynomial.hermite.hermgauss(24)
    grid = (2*x**2)
    p = w/np.sqrt(pi)
    mag = sum(np.meshgrid(grid,grid,grid,indexing='ij')).ravel()
    weights = np.einsum('i,j,k->ijk',p,p,p).ravel()
    val = np.exp(-.25*mag)
    # Integrate independent X,Y with bounded radial perturbation
    # density multiplier 1+eps*h(X)*h(Y) where E h=0.
    h = val-weights@val
    variance = weights@(h*h)
    for eps in (.01,.005):
        corr = eps*variance
        exact = eps*((1+1.)**-1.5-(1+.5)**-3)
        assert abs(corr-exact)<1e-11
        print('orthogonal subspaces, tilt %.4g, singlet correlation %.7g'%(eps,corr))


def rare_flag():
    for eps in (1e-2,1e-4,1e-6):
        channel = np.array([[1-eps**2,eps**2],[eps**2,1-eps**2]])
        joint = channel.T@np.diag([1-eps,eps])@channel
        margin = joint.sum(axis=0)
        info = np.sum(joint*np.log(joint/np.outer(margin,margin)))
        corr = (joint[1,1]-margin[1]**2)/(margin[0]*margin[1])
        assert 0<info< -eps*np.log(eps)-(1-eps)*np.log(1-eps)
        assert 1-2*eps < corr < 1
        print('rare flag %.6g, MI %.6g, correlation %.8f'%(eps,info,corr))


if __name__=='__main__':
    block_check()
    history_check()
    rare_flag()
