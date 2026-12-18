"""E42–E43. Floating-point diagnostics, independent of Claude's grid solver."""
from math import cos, exp, log, pi, sqrt, tanh
import numpy as np
from scipy.linalg import eigh


def deep_wells(beta, gamma, n=384):
    x = 2*pi*np.arange(n)/n
    weight = np.exp(-gamma*np.cos(2*x)/2)
    kernel = np.exp(beta*np.cos(x[:, None]-x[None, :]))
    transfer = kernel*np.outer(weight, weight)
    ev, vec = eigh(transfer, subset_by_index=(n-2, n-1))
    mass = log(ev[1]/ev[0])
    psi = np.abs(vec[:, -1])
    p = transfer*np.outer(psi, psi)/ev[1]
    # A C1 test that equals +/-1 outside |sin x| < 1/4.
    z = np.clip(4*np.sin(x), -1, 1)
    g = (3*z-z**3)/2
    grad = 6*(1-z*z)*np.cos(x)
    H = g[:, None]+g[None, :]
    var = np.sum(p*(H-np.sum(p*H))**2)
    cost = 2*np.sum(p*grad[:, None]**2)
    return mass, cost/var


def relative_peak(beta, n=65536):
    # Faithful circle representation diag(exp(ix), exp(2ix)).
    # Global maximum at 0, secondary maximum at pi, saddle at cos x=-1/4.
    x = 2*pi*np.arange(n)/n
    c = np.cos(x)
    p = np.exp(beta*((c+np.cos(2*x))/2-1))
    p /= p.sum()
    fourier = np.fft.rfft(p).real
    assert np.argmax(fourier[1:]) == 0
    r = fourier[1]
    B = 2.5*beta
    z = np.clip(8*(c+.25), -1, 1)
    test = .5-.25*(3*z-z**3)
    deriv = 6*np.sin(x)*(1-z**2)
    # Relative readings have W = Var H by translation invariance.
    quotient = 2*(p@deriv**2)/(p@(test-p@test)**2)
    # For additive cos(X)+cos(Y), D/Var=1/(1+r), W/Var=(1-r)/2.
    alpha = .5
    repaired_trial = 1/(1+r)+alpha*(1-r)/2
    comparison = B*(1/r-1)
    assert .5 <= repaired_trial <= comparison + alpha*(1-r)/2 + 1e-10
    assert log(1+.5/(B+.25)) <= -log(r)
    return comparison, quotient, repaired_trial


def center_curvature(n):
    # Test a geodesic through the first central element in SU(n).
    rng = np.random.default_rng(n)
    a = rng.normal(size=n)
    a -= a.mean()
    a /= np.linalg.norm(a)
    theta = 2*pi/n
    def trace(t):
        return np.cos(theta+t*a).mean()
    h = 1e-3
    curvature = (trace(h)+trace(-h)-2*trace(0))/h**2
    np.testing.assert_allclose(curvature, -cos(theta)/n, atol=2e-8)
    return curvature


if __name__ == '__main__':
    print("center second derivative", [(n, center_curvature(n)) for n in (3, 4, 5, 6)])
    print("beta=2, gamma, transfer gap, pair trial upper")
    for gamma in (2, 4, 8, 12, 16):
        m, upper = deep_wells(2, gamma)
        np.testing.assert_allclose([m, upper], deep_wells(2, gamma, 512), rtol=.003)
        print(f"{gamma:2d} {m:.8f} {upper:.5e}")
    assert abs(m+log(tanh(2))) < .003 and upper < 1e-9
    print("beta, B(exp(m)-1), rare test upper, refreshed trial upper")
    for beta in (4, 8, 16, 32, 64):
        result = relative_peak(beta)
        np.testing.assert_allclose(result, relative_peak(beta, 32768), rtol=1e-6)
        print(beta, *(f"{x:.7g}" for x in result))
    assert result[1] < 1e-11 and result[2] < .51
