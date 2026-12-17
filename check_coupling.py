"""Cross-check the bit cut, then bound the continuous two-square kernel."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.special import ndtr
from check_lift import bessel


def bit(J, A):
    # Rows y and columns x. R(y,x') is the submeasure carrying the bit.
    n = len(J)
    mu = J.sum(0)
    mass = J[:, A].sum(1)
    p = mass.sum()
    cuts = []
    for B in product([False, True], repeat=n):
        B = list(B)
        cuts.append(np.maximum(0, mass-J[:, np.logical_not(B)].sum(1)).sum()-p*mu[B].sum())
    row = np.kron(np.eye(n), np.ones((1,n)))
    col = np.kron(np.ones((1,n)), np.eye(n))
    opt = linprog(np.r_[np.zeros(n*n), np.ones(n)],
                  A_eq=np.c_[row, np.zeros((n,n))], b_eq=mass,
                  A_ub=np.c_[col, -np.eye(n)], b_ub=p*mu,
                  bounds=[(0,x) for x in J.ravel()]+[(0,None)]*n)
    assert opt.success and abs(opt.fun-max(cuts)) < 1e-9
    independent = np.maximum(0, (mass/J.sum(1))@J-p*mu).sum()
    assert opt.fun <= independent+1e-9
    return np.array([max(cuts), independent])/(p*(1-p))


def shared(beta=F(8,5), N=8):
    # Representation dimensions on the shared and two outer paths.
    low = bessel(beta,1)[0]
    k = [None, F(1)] + [bessel(beta,j)[1]/low for j in range(2,2*N+1)]
    w = sum(a*i*j*k[a]*k[i]**3*k[j]**3
            for i in range(1,N+1) for j in range(1,N+1)
            for a in range(abs(i-j)+1,i+j,2))-1
    j = N+1
    ratio = F((j+1)**2,j*j)*(beta/(2*(j+1)))**3
    assert ratio < 1
    tail = j*j*k[j]**3/(1-ratio)
    w += 2*tail*(tail+sum(i*i*k[i]**3 for i in range(1,N+1)))
    lower = ((1-w)/(1+w))**2
    assert isinstance(w,F) and 0 < w < F(153,1000) and lower > F(54,100)
    print('two squares at', beta, 'absolute deviation <=', float(w), 'pair >=', float(lower))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    rng = np.random.default_rng(92)
    for n in range(2,9):
        for _ in range(10):
            J = rng.exponential(size=(n,n))
            J = J+J.T
            bit(J/J.sum(), [0])
    for r in [.3, .5, .7, .9]:
        d = bit((1-r)*np.ones((2,2))/4+r*np.eye(2)/2, [0])
        assert np.allclose(d, [max(2*r-1,0), r*r])
        print('binary', r, 'optimal and independent', d)
    r, a, b = .95, .8, .3
    s = np.sqrt(1-r*r)
    for L in [4,8,12,16]:
        p = ndtr(-L)
        bound = 1-ndtr((a-r)*L/s)-ndtr((b-r*a)*L/s)/p-ndtr(-b*L)/(1-p)
        print('Gaussian rare event threshold', L, 'TV at least', bound)
    assert bound > .999
    shared()
