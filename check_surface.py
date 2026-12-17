"""Check the SU(2) brick's one-color Hessian, quotient and slice correlation."""
from itertools import product, combinations
from math import asinh, pi, sin, sinh, sqrt
import numpy as np
from scipy.linalg import block_diag, eigh, solve


def brick(n):
    sites = list(product(range(n+1), repeat=3))
    nodes = {x: i for i, x in enumerate(sites)}
    edges = {(x, a): j for j, (x, a) in enumerate(
        (x, a) for x in sites for a in range(3) if x[a] < n)}
    def shift(x, a):
        return tuple(v+(b == a) for b, v in enumerate(x))
    d = np.zeros((len(edges), len(nodes)))
    k = np.array([sum(t in (0, n) for t in x) for x in sites])
    wall = np.zeros(len(edges))
    keep = np.ones(len(edges), bool)
    v = np.zeros(len(edges))
    for (x, a), j in edges.items():
        y = shift(x, a)
        d[j, nodes[x]], d[j, nodes[y]] = -1, 1
        wall[j] = sum(t in (0, n) for b, t in enumerate(x) if b != a)
        if a == 0:
            v[j] = sin(pi*x[1]/n)*sin(pi*x[2]/n)
            if not k[nodes[y]]:
                keep[j] = False
    curl = []
    for x in sites:
        for a, b in combinations(range(3), 2):
            if max(x[a], x[b]) < n:
                row = np.zeros(len(edges))
                row[[edges[x, a], edges[shift(x, a), b]]] = 1
                row[[edges[x, b], edges[shift(x, b), a]]] = -1
                curl.append(row)
    c = np.array(curl)
    assert not np.any(c@d)
    B = c.T@c + np.diag(wall)
    M = np.eye(len(edges)) - d@solve(d.T@d + np.diag(k), d.T, assume_a='pos')
    for op in (B, M):
        assert np.max(abs(op@d[:, k == 0])) < 1e-11
    trial = v@B@v/(v@M@v)
    J = np.eye(len(edges))[:, keep]
    lam, modes = eigh(J.T@B@J, J.T@M@J, subset_by_index=[0, 0])
    assert 0 < lam[0] <= trial+1e-12 <= bound(n)+2e-12
    return B, M, J, M@J@modes[:, 0], lam[0], trial


def bound(n):
    return 8*sin(pi/(2*n))**2/(1-2/n)


def ratio(n, i, lam):
    k = 2*asinh(sqrt(lam)/2)
    return sinh(i*k)/sinh((n-i)*k)


def original_hessian(n):
    # Assemble every 4D squared curl and each mixed plaquette with one free link.
    # Order all spatial slices first, then all temporal edges.
    sites = list(product(range(n+1), repeat=4))
    def shift(x, a):
        return tuple(v+(b == a) for b, v in enumerate(x))
    links = [(x, a) for x in sites for a in range(1, 4) if x[a] < n]
    cut = len(links)
    links.extend((x, 0) for x in sites if x[0] < n)
    index = {key: j for j, key in enumerate(links)}
    H = np.zeros((len(links), len(links)))
    signs = np.array([1, 1, -1, -1])
    for (x, a), j in index.items():
        for b in range(4):
            if a != b and x[b] in (0, n):
                H[j, j] += 1
            if a < b and x[b] < n:
                loop = [j, index[shift(x, a), b], index[shift(x, b), a], index[x, b]]
                H[np.ix_(loop, loop)] += np.outer(signs, signs)
    return H, cut


def direct(n, B, M, J, h, lam):
    # Both endpoint slices are unquotiented. Interior slices have a forest fixed.
    I = np.eye(len(B))
    Q = block_diag(I, *([J]*(n-1)), I)
    T = np.diff(np.eye(n+1), axis=0)
    H = np.kron(np.eye(n+1), B) + np.kron(T.T@T, M)
    H[:len(B), :len(B)] += I
    H[-len(B):, -len(B):] += I
    original, cut = original_hessian(n)
    cross = original[cut:, :cut]
    schur = original[:cut, :cut] - cross.T@solve(original[cut:, cut:], cross, assume_a='pos')
    assert np.max(abs(H-schur)) < 1e-11
    i = (7*n)//16
    F = Q.T@np.kron(np.eye(n+1)[:, [i, n-i]], h[:, None])
    P = Q.T@H@Q
    def corr(P, F):
        cov = F.T@solve(P, F, assume_a='pos')
        return cov[0, 1]/sqrt(cov[0, 0]*cov[1, 1])
    lift = block_diag(Q, np.eye(len(original)-cut))
    independent = corr(lift.T@original@lift, np.pad(F, ((0, len(original)-cut), (0, 0))))
    inside = slice(len(B), -len(B))
    fixed = corr(P[inside, inside], F[inside])
    full = corr(P, F)
    assert abs(independent-full) < 1e-10
    assert abs(fixed-ratio(n, i, lam)) < 1e-10 and full >= fixed-1e-10
    print(f'  projected correlation i={i}  fixed={fixed:.8f}  free={full:.8f}')


def overlap_certificate():
    """Rational interval bounds for the four ranges in surface.md."""
    from fractions import Fraction as F
    from math import factorial
    def partial(x):
        return sum(x**k/factorial(k) for k in range(1, 16, 2))
    def upper(x):
        return partial(x) + x**17/factorial(17)/(1-x*x/(18*19))
    assert 2*F(22, 7)**2 < F(9, 2)**2
    assert 4*F(63, 100)**3 > 1
    for a, b, lo, hi in [(50, 56, 32, 30), (56, 59, 18, 17),
                         (59, 61, 12, 10), (61, 63, 8, 5)]:
        x, y = F(a, 100), F(b, 100)
        lower = (partial(F(9, 2)*(1-y))/upper(F(9, 2)*y))**2
        assert lower > F(lo, 100) > F(hi, 100)
        assert (1-F(hi, 100))**2 < 4*x**3
        print(f'child fraction {a}-{b}%: signal > {lo}%, threshold < {hi}%')


if __name__ == '__main__':
    for n in (3, 4, 5, 6):
        B, M, J, h, lam, trial = brick(n)
        print(f'n={n}  lambda={lam:.8f}  trial={trial:.8f}  bound={bound(n):.8f}')
        if n <= 4:
            direct(n, B, M, J, h, lam)
    for n in (16, 32, 64, 128, 1024):
        r = ratio(n, 7*n//16-1, bound(n))
        assert r > 5/32
        print(f'n={n}  analytic lower bound={r:.8f}')
    print('limit', sinh(7*pi*sqrt(2)/16)/sinh(9*pi*sqrt(2)/16))
    overlap_certificate()
