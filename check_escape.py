"""Finite equilibrium exit tests. No Wilson samples or fitted constants."""
from math import comb
import numpy as np
from scipy.special import expit
from scipy.stats import binom


def independent(n):
    # Retain each spin with probability .8, else replace by a fair coin.
    j = np.arange(n + 1)
    p = binom.pmf(j, n, .5)
    transition = np.array([np.convolve(binom.pmf(j[:k+1], k, .9),
                                       binom.pmf(j[:n-k+1], n-k, .1)) for k in j])
    return p, transition


def well(n):
    j = np.arange(n + 1)
    m = 2*j - n
    logw = 1.6*m*m/(2*n) - .04*m
    p = np.array([float(comb(n, int(k))) for k in j]) * np.exp(logw - logw.max())
    p /= p.sum()
    birth = (n-j[:-1])/n * expit(np.diff(logw))
    death = j[1:]/n * expit(-np.diff(logw))
    step = np.diag(birth, 1) + np.diag(death, -1)
    step += np.diag(1 - step.sum(axis=1))
    return p, np.linalg.matrix_power(step, n)


def experiment(n, law):
    p, K = law(n)
    bad = np.arange(n+1) >= .7*n
    mass = p[bad].sum()
    flow = p[:, None]*K
    assert np.max(abs(K.sum(axis=1)-1)) < 1e-12
    assert np.max(abs(flow-flow.T)) < 1e-13
    exit_rate = flow[bad][:, ~bad].sum()/mass
    print(f'{law.__name__:11} {n:4}  {mass:.6g}  {K[-1, bad].sum():.9g}  {exit_rate:.6g}')
    if law is independent:
        # Exercise the superlevel-set proof for a family of nonnegative functions.
        r = .1
        kappa = .2*(1-mass/r)
        assert exit_rate >= kappa > .18
        for seed in range(20):
            psi = np.random.default_rng(seed).exponential(size=n+1)*(.01+bad)
            a = psi**2
            positive_drop = np.sum(flow*np.maximum(a[:, None]-a, 0))
            excess = p@((bad-r)*a)
            assert kappa*excess <= positive_drop + 1e-14
            assert positive_drop <= np.sqrt((p@a)*np.sum(flow*(psi[:, None]-psi)**2))+1e-14
    return mass, exit_rate


if __name__ == '__main__':
    print('model        size  equilibrium  after_all_plus  exit_given_event')
    for model in (independent, well):
        values = [experiment(n, model) for n in (100, 200, 400)]
        assert np.all(np.diff(values, axis=0)[:, 0] < 0)
        assert values[-1][1] > .99 if model is independent else values[-1][1] < 1e-15
