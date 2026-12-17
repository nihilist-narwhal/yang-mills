"""Enumerate a conditional exception and check constants for collar.md."""
from itertools import product
from math import exp, pi, sqrt
import numpy as np


def check_markers():
    # Open Ising chain. S,T at sites 0,7. A+ = 1..6, A = 2..5.
    # An absent marker pins its nearest neighbor strongly toward plus.
    bits = np.asarray(list(product((0, 1), repeat=8)))
    spin = 2*bits-1
    left, right = bits[:, 0], bits[:, 7]
    E = left*right == 1
    coupling, field, penalty = 1.2, 7., 14.
    H = coupling*np.sum(spin[:, 1:6]*spin[:, 2:7], axis=1)
    H += field*((1-left)*spin[:, 1]+(1-right)*spin[:, 6])-penalty*(left+right)
    prob = np.exp(H)
    prob /= prob.sum()

    def project(free, u):
        fixed = sorted(set(range(8))-set(free))
        key = bits[:, fixed]@(2**np.arange(len(fixed)))
        return (np.bincount(key, weights=prob*u)/np.bincount(key, weights=prob))[key]

    def loss(free, u):
        return u-project(free, u)

    def norm2(u):
        return prob@(u*u)

    single = 1/(1+exp(penalty-field))
    for mask in ([0], [7]):
        np.testing.assert_allclose(project(mask, E).max(), single)
    good = []
    for a, b in product((0, 1), repeat=2):
        cond = prob[(left == a) & (right == b)].reshape(2, 16, 2).sum(axis=1)
        K = cond/np.sqrt(np.outer(cond.sum(1), cond.sum(0)))
        rho = np.linalg.svd(K, compute_uv=False)[1]
        if a*b:
            bad = rho
        else:
            good.append(rho)
    print('end norm, good and bad', max(good), bad)
    assert max(good) < 5/32 < bad
    rng = np.random.default_rng(12)
    # Overlapping cuts beyond A would need a larger graph. Check the
    # noncommuting energy inequality on the full chain for arbitrary inputs.
    schedule = [[0, 1], [1, 2], [1, 2, 3], [6, 7], [4, 5, 6], [2, 3, 4]]
    witness = rng.normal(size=len(prob))
    assert norm2(project([3, 4], project([2, 3], witness))-
                 project([2, 3], project([3, 4], witness))) > 1.e-10
    for h in (witness, E*spin[:, 2], spin[:, 4]):
        v = h
        total = 0.
        for mask in schedule:
            v = project(mask, v)
            total += norm2(loss(mask, h))
        movement = 2*(prob@(h*(h-v)))
        assert -1.e-25 <= movement <= 4*total+1.e-25
    # In this geometry the two markers can be refreshed beyond A.
    rho_table = np.array(good+[bad])[2*left+right]
    r0 = project([0], project([7], rho_table)).max()
    assert r0 < .01
    print('refreshed worst expected correlation', r0)
    for u in [rng.normal(size=len(prob)) for _ in range(10)]+[E*spin[:, 3]]:
        A = loss(range(2, 6), u)
        U = loss(range(1, 7), u)
        mix = loss([7], loss([0], u))
        np.testing.assert_allclose(loss([7], loss([0], A)), loss(range(2, 6), mix),
                                   atol=1.e-13)
        assert norm2(E*A) <= 4*single*norm2(A)+2*norm2(mix)+1.e-50
        assert norm2((~E)*A) <= norm2((~E)*U)+1.e-50
        child = norm2(loss(range(1, 6), u))+norm2(loss(range(2, 7), u))
        r1 = .05
        sweep_cost = norm2(loss([0], u))+norm2(loss([7], u))
        upper = r1*norm2(A)+4*r1/(r1-r0)*sweep_cost
        assert prob@(rho_table*A*A) <= upper
        assert (1-r1)*norm2(A) <= child+4*r1/(r1-r0)*sweep_cost
        assert (1-4*single)*norm2(A) <= child/(1-max(good))+2*norm2(mix)
    print(f'bad probability {prob@E:.4g}, share of last target loss {norm2(E*A)/norm2(A):.4g}')
    assert norm2(E*A) > .9999*norm2(A)


def iteration(b, k=19, r=.05, p=.005, J=8):
    lam = 1+8/b
    w = 9*lam**4/16
    N = w**(-k)
    L, D = 2*w/(1-r)/(1-2*p), 2*J/(1-2*p)
    closed = (L**(4*k)+D/N**4*((L/w)**(4*k)-1)/(L/w-1))/N**2
    lengths = np.full(4, N)
    volumes = []
    for j in range(4*k):
        volumes.append(np.prod(lengths))
        assert min(lengths) >= 1/lam**3-1.e-10
        lengths *= lam
        lengths[j % 4] *= 9/16
    np.testing.assert_allclose(lengths, 1.)
    cost = 1.
    for vol in volumes[::-1]:
        cost = L*cost+D/vol
    np.testing.assert_allclose(cost/N**2, closed)
    threshold = (2*sqrt(2)/pi)**8*(1-1/N)**6/(32*pi**2/3*(1+1/b)**6)
    print(f'b={b:.3g}  largest ratio={N:.3f}  cost={closed:.8f} threshold={threshold:.8f}')
    return closed < threshold


if __name__ == '__main__':
    check_markers()
    cap = exp(3)*pi**5/32
    print(f'union budget for two marks on eight lines {16*cap*.01**3:.7f}')
    assert 16*cap*.01**3 < .005
    assert iteration(1.e6)
    assert iteration(float('inf'))
