"""Typical endpoint observations on one SU(2) rotor with a trace field."""
import numpy as np
from scipy.special import roots_legendre, logsumexp


def grid(a,b,n):
    x,w = roots_legendre(n)
    return (a+b+(b-a)*x)/2,(b-a)*w/2


def compute(beta,n):
    # The angular quadrature carries normalized class Haar measure.
    theta = np.pi*np.arange(1,n+1)/(n+1)
    x,s = np.cos(theta),np.sin(theta)
    u,v = theta[:,None],theta[None,:]
    K = np.exp(beta*(np.cos(u-v)-1))*(-np.expm1(-2*beta*np.sin(u)*np.sin(v)))
    M = np.exp(beta*(x-1)/2)
    T = M[:,None]*K*M[None,:]
    # Positive iteration avoids sign noise in remote tails.
    psi = M*s
    for _ in range(60):
        psi = T@psi
        psi /= np.linalg.norm(psi)
    assert np.linalg.norm(T@psi/(psi@T@psi)-psi)<1e-12
    f = (x-psi**2@x)*psi
    residual = f@f - f@T@f/(psi@T@psi)
    scale = np.sqrt(beta)
    q,wq = grid(-4*scale-10,10,n)
    r,wr = grid(0,2*scale+10,n)
    # Center the scalar observation at 2*beta and integrate directions.
    base = (2*beta+scale*q[:,None])*(x-1)+np.log(s*psi*M)
    rows = []
    for radius,weight in zip(r,wr):
        a = scale*radius*s
        log_sinhc = a+np.log(-np.expm1(-2*a))-np.log(2*a)
        langevin = 1/np.tanh(a)-1/a
        small = a<1e-3
        langevin[small] = a[small]/3-a[small]**3/45
        logits = base+log_sinhc
        norm = logsumexp(logits,axis=1)
        p = np.exp(logits-norm[:,None])
        density = np.log(wq*weight*radius**2)-(q*q+radius**2)/2+2*norm
        # Projected conditional means in the scalar and axial directions.
        axial = s*langevin
        dx = x-(p@x)[:,None]
        dy = axial-(p@axial)[:,None]
        xx = (p*dx*dx).sum(axis=1)
        xy = (p*dx*dy).sum(axis=1)
        yy = (p*dy*dy).sum(axis=1)
        def top(y):
            return (xx+y+np.hypot(xx-y,2*xy))/2
        projected = top(yy)
        cross = p@(s*s*langevin/a)
        full_y = yy+p@(s*s*(1-2*langevin/a-langevin**2))
        # X,Y independent and identically distributed given Z_beta.
        full = 2*np.maximum(top(full_y),cross)
        rows.append(np.array([density,xx,xx**2+xy**2,xx*projected,xx*full]))
    logp,var,cov2,proj,raw = np.hstack(rows)
    weights = np.exp(logp-logsumexp(logp))
    value = weights@var
    assert abs(value/residual-1)<1e-8
    rates = beta*np.array([weights@w for w in [cov2,proj,raw]])/value
    assert 0<=rates[0]<=rates[1]<=rates[2]
    return rates


if __name__=='__main__':
    print("beta, beta times: exact endpoint rate, projected bound, raw bound")
    for b in (16,32,64,128):
        coarse = compute(b,120)
        fine = compute(b,180)
        assert max(abs(coarse-fine))<1e-7
        print(b,*(f"{x:.8f}" for x in fine))
