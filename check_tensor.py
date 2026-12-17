"""Free 4D curl model. Check conditioning, color singlets and pair fusion."""
from itertools import product, combinations
from math import pi
import numpy as np


def cov(n, x, y, fixed):
    """One-color covariance between parallel 01 plaquettes.
    Fixed means tangential boundary links fixed, hence relative complex.
    """
    lam, weights = [], []
    for j, (u, v) in enumerate(zip(x, y)):
        edge = j < 2
        length = n - int(fixed)
        k = np.arange(int(edge != fixed), length)
        t = k*pi/length
        trig = np.cos if edge == fixed else np.sin
        offset = .5*(1-int(fixed)+int(edge))
        lam.append(4*np.sin(t/2)**2)
        weights.append((2-(k == 0).astype(float))/length *
                       trig((u+offset)*t)*trig((v+offset)*t))
    def flatten(xs, f):
        return f(xs[0][:, None], xs[1]).ravel()
    a, b = flatten(lam, np.add), flatten(lam[2:], np.add)
    c, d = flatten(weights, np.multiply), flatten(weights[2:], np.multiply)
    # The two derivative directions cannot both have zero eigenvalue
    # in the free case. The other two are positive in the fixed case.
    total = 0.
    for i in range(0, len(a), 128):
        sl = slice(i, i+128)
        total += (a[sl]*c[sl]) @ ((1/(a[sl,None]+b)) @ d)
    return total


def dense(n, points, fixed):
    from check_patch import curl
    d, _ = curl(n)
    grid = list(product(range(n), repeat=4))
    edges = [(x,i) for x in grid for i in range(4) if x[i]<n-1]
    labels = [(x,i,j) for x in grid for i,j in combinations(range(4),2)
              if max(x[i],x[j])<n-1]
    ix = [labels.index((x, 0, 1)) for x in points]
    if fixed:
        d = d[:, [all(0<x[j]<n-1 for j in range(4) if j != i)
                  for x,i in edges]]
    u, s, _ = np.linalg.svd(d, full_matrices=False)
    a = u[ix][:,s>1.e-9]
    return a @ a.T


def matrices(n, points):
    def entry(fixed):
        return np.array([[cov(n,x,y,fixed) for y in points] for x in points])
    c, residual = entry(False), entry(True)
    m = c-residual
    assert np.linalg.eigvalsh(m)[0] >= -1e-13
    return c, residual, m


def pair(c,m):
    # S_i = :|F_i|^2: (3 colors). Replicas share the exterior signal M.
    # S_1 S_2 has second-chaos component 4*C12 sum_a :F1a F2a:.
    a, b, d = m[0,0], m[0,1], m[1,1]
    second = 48*c[0,1]**2*(a*d+b*b)
    fourth = 36*(a*a*d*d+b**4)+48*a*d*b*b
    return np.sqrt(second), np.sqrt(fourth)


def wick_check(c, m):
    # Independent check via cumulants of Gaussian sums of squares.
    # Joint covariance in two replicas sharing the boundary.
    from itertools import permutations
    g = np.block([[c,m],[m,c]])
    out = 36*(g[0,2]**2*g[1,3]**2+g[0,3]**2*g[1,2]**2)
    for p in permutations([1,2,3]):
        i,j,k = p
        out += 24*g[0,i]*g[i,j]*g[j,k]*g[k,0]
    assert np.isclose(out, sum(x*x for x in pair(c,m)), rtol=1e-10, atol=1e-38)


def test():
    for n in (3,4):
        pts = [(0,0,1,1), (1,1,1,1)]
        c,r,m = matrices(n,pts)
        for fixed,mat in enumerate((c,r)):
            assert np.max(abs(mat-dense(n,pts,bool(fixed))))<1e-11
        wick_check(c,m)
    print("Dense projection and shared-boundary Wick checks passed")
    print("n  gap  n^4*explained_linear_fraction  n^4*gap^4*norm2  n^8*norm4")
    for n in (8,16,32,64):
        for gap in (1, n//4):
            x = (n//2-1,)*2+(n//2-1-gap//2, n//2-1)
            y = (x[0],x[1],x[2]+gap,x[3])
            c,r,m = matrices(n,[x,y])
            wick_check(c,m)
            second, fourth = pair(c,m)
            print(n, gap, *(f"{q:.6g}" for q in
                           (n**4*m[0,0]/c[0,0],n**4*gap**4*second,n**8*fourth)))


if __name__ == "__main__":
    test()
