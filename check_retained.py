"""What fraction of a prediction requires the hidden loop or its orientation?"""
import numpy as np
from check_valley import model


def projection(psi, state, axes):
    # state = psi * f, with quadrature weights absorbed into psi.
    den = np.sum(psi**2, axis=axes, keepdims=True)
    num = np.sum(psi*state, axis=axes, keepdims=True)
    return psi*np.divide(num, den, out=np.zeros_like(num), where=den > 0)


def fractions(psi, state):
    state = state/np.linalg.norm(state)
    assert abs(np.sum(psi*state)) < 1e-7
    def loss(*axes):
        return np.sum((state-projection(psi, state, axes))**2)
    return np.array([loss(1, 2), loss(2), loss(1), loss(0, 1)])


def probe(psi, prediction, slow, centered, gap, var, corr, lag, odd):
    assert abs(np.linalg.norm(psi)-1) < 1e-8
    assert abs(np.linalg.norm(slow)-1) < 1e-8
    initial = centered*psi
    assert abs(np.sum(initial*prediction)/var-corr) < 1e-8
    assert abs(np.sum(slow*prediction)-np.exp(-gap*lag)*np.sum(slow*initial)) < 1e-8
    assert np.max(abs(prediction-prediction[:, :, ::-1])) < 1e-7
    p, e = fractions(psi, prediction), fractions(psi, slow)
    amp = np.sum(prediction**2)/var
    assert corr*corr <= amp+1e-10
    print(f' {lag:2} {amp:.6f}', *(f'{x:.7f}' for x in [1-corr*corr/amp, *p, *e]), flush=True)
    partner, ogap, z = odd
    assert np.linalg.norm(slow+slow.swapaxes(0, 1)) < 1e-6
    assert np.linalg.norm(partner+partner[:, :, ::-1]) < 1e-6
    assert ogap >= gap-1e-8
    assert np.linalg.norm(projection(psi, partner, (2,))) < 1e-7
    imbalance = (centered-centered.swapaxes(0, 1))*psi
    theta = (np.arange(len(z))+.5)*np.pi/(2*len(z))
    radius = np.sin(theta)*np.cos(theta)
    cross = np.outer(radius, radius)[:, :, None]*z*psi
    def fit(u, v):
        return (np.sum(u*v)/np.linalg.norm(v))**2
    extra = [gap, ogap, ogap/gap, fit(slow, imbalance), fit(partner, cross),
             1-fractions(psi, partner)[2], fit(partner, psi*z)]
    print('  gap, partner, ratio, size fit, cross fit, A+z fit, angle fit:', *(f'{x:.8f}' for x in extra), flush=True)
    return np.array([amp, *p, *e, *extra])


if __name__ == '__main__':
    print('beta cut lag power linear-loss  prediction losses (A, AB, Az, z)   slow losses (A, AB, Az, z)')
    for beta, cuts in [(4, (8, 10)), (16, (16, 20)), (64, (32, 40)),
                       (256, (56, 72)), (1024, (80, 96))]:
        runs = []
        for cut in cuts:
            print(f'{beta:4} {cut:3}', end='', flush=True)
            model(beta, cut, cut+(12 if beta <= 64 else 24),
                  partner=True, observe=lambda *args: runs.append(probe(*args)))
        delta = abs(runs[1]-runs[0])
        # The last two fits use the folded angle, discontinuous at the equator.
        assert delta[:-2].max() < 1e-4 and delta[-2:].max() < 5e-4
        print('max change', delta.max())
