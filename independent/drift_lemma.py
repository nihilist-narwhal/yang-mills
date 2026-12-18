"""Stress test of the 'local drift lemma' proposed in note 10, on the exact
ground state of the quantum XY (O(2) rotor) chain.

H = (g^2/2) sum_i m_i^2 + (1/g^2) sum_i (1 - cos(theta_i - theta_{i+1})),
periodic chain of N rotors, beta = 1/g^2. Fourier basis m in {-K..K}^N with
sum m = 0 (the vacuum sector of the global U(1)). The ground state is real
and even, psi(theta) = sum_m c_m cos(m . theta).

Lemma under test, for the bond B = (0,1) with action S_B = 1 - cos(phi_0):
    grad log psi . grad S_B <= -c beta |grad S_B|^2 + C   where S_B is large.
At fixed phi_0 this is   D := grad log psi . grad S_B / |grad S_B|^2
                             <= -c beta + C / (2 sin^2 phi_0).
We maximize D over the other N-1 bond angles. If max D / beta does not
stay below a negative constant as beta grows, the lemma fails at lattice
scale. D > 0 means the vacuum pushes the bond toward even larger action.

Run: python3 -B independent/drift_lemma.py
"""
import itertools
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize


def basis(N, K):
    ms = [m for m in itertools.product(range(-K, K + 1), repeat=N) if sum(m) == 0]
    return np.array(ms), {m: i for i, m in enumerate(ms)}


def hamiltonian(N, K, g2):
    B, index = basis(N, K)
    dim = len(B)
    diag = 0.5 * g2 * (B ** 2).sum(axis=1) + N / g2
    rows, cols = [], []
    for a, m in enumerate(B):
        for i in range(N):
            j = (i + 1) % N
            mm = list(m); mm[i] += 1; mm[j] -= 1
            if abs(mm[i]) <= K and abs(mm[j]) <= K:
                b = index[tuple(mm)]
                rows += [a, b]; cols += [b, a]
    H = sp.coo_matrix((np.full(len(rows), -0.5 / g2), (rows, cols)), shape=(dim, dim)).tocsr()
    H = H + sp.diags(diag)
    return B, H


def ground(N, K, g2):
    B, H = hamiltonian(N, K, g2)
    w, v = eigsh(H, k=2, which="SA")
    o = np.argsort(w)
    c = v[:, o[0]]
    if c[np.argmax(np.abs(c))] < 0:
        c = -c
    return B, c, w[o[1]] - w[o[0]]


def logpsi_grad(B, c, theta):
    ph = B @ theta
    psi = c @ np.cos(ph)
    grad = -(c * np.sin(ph)) @ B
    return psi, grad / psi


def drift(B, c, theta):
    phi0 = theta[1] - theta[0]
    psi, gl = logpsi_grad(B, c, theta)
    if psi <= 0:
        return -np.inf
    return (gl[1] - gl[0]) / (2 * np.sin(phi0))


def worst_drift(B, c, N, phi0, rng, starts=40):
    """Maximize D over theta_2..theta_{N-1} with theta_0 = 0, theta_1 = phi0."""
    best = -np.inf
    def f(free):
        th = np.concatenate([[0.0, phi0], free])
        return -drift(B, c, th)
    for s in range(starts):
        x0 = rng.uniform(-np.pi, np.pi, N - 2) if s else np.full(N - 2, phi0) * np.arange(2, N)
        r = minimize(f, x0, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-6, "fatol": 1e-9})
        best = max(best, -r.fun)
    return best


def gaussian_worst(N, phi0, g2):
    """Harmonic vacuum: D = -(Omega phi)_0 / (2 g^2 sin phi0), Omega = sqrt(-Delta)
    on the ring, other bonds |phi_j| <= pi (ignoring the winding constraint)."""
    k = 2 * np.pi * np.arange(N) / N
    om = 2 * np.abs(np.sin(k / 2))
    Om = np.real(np.fft.ifft(om))
    Om0 = np.roll(Om, 0)
    diag, off = Om0[0], Om0[1:]
    worst = diag * phi0 + np.sum(np.where(off < 0, off * np.pi, -off * np.pi))
    return -worst / (2 * g2 * np.sin(phi0))


if __name__ == "__main__":
    rng = np.random.default_rng(11)
    for N, K in ((4, 4), (6, 3)):
        print(f"\nN = {N} rotors, |m_i| <= {K}")
        print("beta=1/g^2  gap(sector 0)   phi0   D at others=0   worst D     worst D/beta   Gaussian worst D/beta")
        for g2 in (4.0, 2.0, 1.0, 0.5, 0.25):
            B, c, gap = ground(N, K, g2)
            beta = 1 / g2
            for phi0 in (np.pi / 2, 2.0):
                th = np.array([0.0, phi0] + [phi0] * (N - 2))
                d0 = drift(B, c, th)
                dw = worst_drift(B, c, N, phi0, rng, starts=12 if N == 6 else 25)
                gw = gaussian_worst(N, phi0, g2)
                print(f"{beta:<10} {gap:.4e}    {phi0:.3f}  {d0:+.4e}     {dw:+.4e}  {dw / beta:+.4f}       {gw / beta:+.4f}")
