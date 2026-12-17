"""Stationary pair errors for ordinary and rare two-state signals."""
import numpy as np


def test(p, q):
    mu = np.array([p, 1-p])
    f = np.array([1-p, -p])/np.sqrt(p*(1-p))
    P = q*np.eye(2)+(1-q)*np.tile(mu, (2, 1))
    assert np.allclose(P@f, q*f)
    # For a two-state input, maximize the contrast seen on the first atom.
    angle = np.arctan2(2*f[0], 1-f[0]**2)
    d = (1-f*f)*np.cos(angle)+2*f*np.sin(angle)
    assert abs(.5*(mu@abs(d))-1) < 1e-12
    low = 2/np.pi-2*np.sqrt(1-q*q)
    scores = []
    for mode in ('keep', 'independent', 'opposite'):
        joint = np.zeros((2, 2))
        for y, row in enumerate(P):
            t = row[0]
            z = {'keep': t, 'independent': t*t, 'opposite': max(0., 2*t-1)}[mode]
            block = np.array([[z, t-z], [t-z, 1-2*t+z]])
            assert np.allclose(block.sum(0), row) and np.allclose(block.sum(1), row)
            joint += mu[y]*block
        score = .5*d@joint@np.sign(d)
        assert score >= low-1e-10
        if mode == 'independent':
            assert abs(score-q*q) < 1e-10
        scores.append(score)
    print(f'p={p:g} q={q:g} interference={mu@abs(f):.6g} lower={low:.5f}', scores)


if __name__ == '__main__':
    for mass in (.5, .02, 1e-8):
        test(mass, .999)
