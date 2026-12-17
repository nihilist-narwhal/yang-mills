"""Reproducible controls for joint.md and rotations.md. No Wilson simulation."""
from itertools import product
from math import asinh, exp, log, pi, sin, sinh, sqrt, tanh
import numpy as np
from scipy.special import ive


def detours():
    unit = np.eye(4, dtype=int)
    for axis in unit:
        zero = np.zeros(4, dtype=int)
        routes = [[zero, axis]]
        for a in unit:
            if a @ axis == 0:
                for b in (a, -a):
                    routes.append([zero, b, b+axis, axis])
        used = set()
        for path in routes:
            for x,y in zip(path,path[1:]):
                e = frozenset((tuple(x), tuple(y)))
                assert e not in used and abs(x-y).sum() == 1
                used.add(e)
        assert len(routes) == 7 and len(used) == 19
    print('All four directions have seven edge-disjoint choices')


def window(n, side):
    w = 2*asinh(sin(pi/n))
    m = n//side
    h = np.arange(m)
    def cov(j):
        return (np.exp(-w*j)+np.exp(-w*(n-j)))/(1-exp(-n*w))
    v = (2*np.dot(m-h,cov(h))-m*cov(0))/m**2
    explained = cov((n-m)//2 + h).mean()**2/cov(0)
    variance = 6*(v**2-explained**2)
    # Strong-read linear noise variance before squaring for unit
    # scaled angle variance, divided by a^2 / L.
    factor = 2*sinh(w)/m*n**2/side
    assert variance > 0 and abs(factor-4*pi) < 1e-4
    return variance, factor


def frame_test(rng):
    # Test a small periodic grid, including re-routing around missing edges.
    n = 10
    shape = (n,)*4
    s = rng.choice([-1,1], shape)
    exact = np.stack([s*np.roll(s,-1,i) for i in range(4)])
    edge = exact*(rng.random(exact.shape)>.09)
    for i in range(4):
        for j in range(4):
            if i == j:
                continue
            for sign in (-1,1):
                t = np.roll(edge[j],1,j) if sign == -1 else edge[j]
                route = t*np.roll(edge[i],-sign,j)*np.roll(t,-1,i)
                assert np.all((route == exact[i]) | (route == 0))
        # Restore only via genuine surviving edges.
        choices = [edge[i]]
        for j in range(4):
            if i != j:
                path = edge[j]*np.roll(edge[i],-1,j)*np.roll(edge[j],-1,i)
                down = np.roll(edge[j],1,j)*np.roll(edge[i],1,j)*np.roll(
                    np.roll(edge[j],1,j),-1,i)
                choices.extend([path,down])
        found = np.sum(np.abs(choices),axis=0)>0
        if i == 0:
            print('Missing edges before and after detours:',
                  np.count_nonzero(edge[i]==0), np.count_nonzero(~found))
    # Take a single color and two spatial directions. FFT normalization
    # preserves the white-noise variance. Set the constant mode to zero.
    lam = sum((4*np.sin(pi*np.arange(n)/n)**2)
              .reshape(tuple(n if j == i else 1 for j in range(4)))
              for i in range(4))
    lam.flat[0] = np.inf
    a = np.stack([np.fft.ifftn(np.fft.fftn(rng.normal(size=shape)) /
                                np.sqrt(lam)).real for _ in range(2)])
    th = rng.uniform(-pi, pi, size=shape)
    t = 10000.
    u = np.stack([np.exp(1j*s*(a[i]/sqrt(t)+np.roll(th,-1,i)-th))
                  for i in range(2)])
    y = u + (rng.normal(size=u.shape)+1j*rng.normal(size=u.shape))/sqrt(t)
    # Check the algebra on the successful branch using the true frame.
    xi = s*np.angle(y/u)
    y = np.where(s==1, y, y.conj())
    f = sqrt(t)*np.angle(y[0]*np.roll(y[1],-1,0) *
                         np.conj(y[1]*np.roll(y[0],-1,1)))
    x = a + sqrt(t)*xi
    curl = np.roll(x[1],-1,0)-x[1]-np.roll(x[0],-1,1)+x[0]
    assert np.max(abs(f-curl))<1e-11
    v = sqrt(2/n**3)*np.cos(2*pi*np.arange(n)/n)
    # psi[i-1]-psi[i]=v[i]
    psi = -np.cumsum(v)
    err = np.max(abs(np.einsum('i,ijkl->l',psi,f) -
                     np.einsum('i,ijkl->l',v,x[1])))
    assert err<1e-11
    print('Shared-link summation error:',err)


def odd_check(rng):
    # Exact finite polynomial expansion is unnecessary here. Apply the
    # identity recursively, grouping all words with the same new support.
    for k in range(1,7):
        signs = np.array(list(product((-1,1),repeat=k)))
        h = 1j*signs*rng.normal(size=k)*.3
        g = rng.normal(size=(k,k))*.1
        g = (g+g.T)/2
        np.fill_diagonal(g,0)
        cross = np.einsum('si,sj,ij->sij',signs,signs,g)
        w = np.exp(h.sum(axis=1)+.5*cross.sum(axis=(1,2)))
        for stop in [None]+list(range(1,k)):
            base = w*signs[:,0]
            if stop is not None:
                base *= signs[:,stop]
            def step(value, used):
                rest = sorted(set(range(k))-used)
                h0 = h[:,sorted(used)].sum(axis=1)
                terms = [cross[:,sorted(used),j].sum(axis=1) for j in rest]
                # 1-exp(-h0 - sum cross) = (1-exp(-sum cross))
                #                  + exp(-sum cross)*(1-exp(-h0)).
                out = (value*np.exp(-sum(terms))*(-np.expm1(-h0))).mean()
                for active in product((0,1),repeat=len(rest)):
                    if not any(active):
                        continue
                    tail = -value.copy()
                    new = used.copy()
                    for j,flag,u in zip(rest,active,terms):
                        if flag:
                            tail *= np.expm1(-u)
                            new.add(j)
                    out += tail.mean() if stop in new else step(tail,new)
                return out
            assert abs(step(base,{0})-base.mean())<1e-12
    print('Odd-factor identity passed, 1 to 6 components')


def character_check():
    # Average over conjugacy classes and compare exact tilted-link multipliers.
    for b in (1,10,100,1000):
        r = .3/sqrt(b+1)
        n = np.arange(2, 10001)
        deficit = 1-np.sin(n*r)/(n*sin(r))
        assert min(deficit)/r**2>.48
        mult = ive(n,b)/ive(1,b)
        assert abs(max(mult)-mult[0]) < 1e-13
        assert (1-max(mult))*(1+b)>1
    print('Character and one-link comparisons passed')


def joint_check(rng):
    # Fundamental times dual. The diagonal invariant is the identity
    # vector and the orthogonal spin-one space contracts by I3/I1.
    eye = np.eye(2)
    singlet = eye.ravel()/sqrt(2)
    proj = np.outer(singlet,singlet)
    def su2():
        q = rng.normal(size=4)
        a,b,c,d = q/np.linalg.norm(q)
        return np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])
    for _ in range(30):
        g = eye
        w = eye
        rel = eye
        for _ in range(3):
            h,z = su2(),su2()
            g = g @ h
            w = w @ h @ z
            rel = rel @ g @ z @ g.conj().T
        assert np.linalg.norm(rel-w @ g.conj().T)<1e-13
        assert np.linalg.norm(np.kron(h,h.conj()) @ singlet - singlet)<1e-13
    for beta in (4,40,400):
        decay = ive(3,beta)/ive(1,beta)
        p = proj + decay*(np.eye(4)-proj)
        for angle in (.01,.2,1.,pi/2,pi-.2,pi):
            z = np.diag(np.exp(1j*angle*np.array([1.,-1.])))
            turn = np.kron(eye,z.conj())
            loss = 1-np.linalg.norm(p @ turn @ p,ord=2)**2
            assert loss >= (1-decay**2)*sin(angle)**2/16 - 2e-14
            if angle == pi:
                assert abs(loss)<2e-14
        print('beta, squared two-step loss at a quarter turn:',
              beta,1-decay**2)
    print('Shared products, invariant line and central exception passed')


if __name__ == '__main__':
    rng = np.random.default_rng(170121)
    detours()
    frame_test(rng)
    odd_check(rng)
    character_check()
    joint_check(rng)
    for side in (16,64,256,1024):
        print('L, pinned variance, noise factor',side,*window(2**16,side))
    limit = 6*((1/tanh(pi))**2-(tanh(pi)/sinh(pi)**2)**2)
    assert abs(window(2**20,4096)[0]-limit)<.02
    for n in (10**6,10**12,10**24):
        p = n**(-.9)
        risk = 4*n**4*p*(3*p)**6
        print('N, path survival upper bound, all-detour risk times N^2:',
              n,exp(-p*n),risk*n*n)
