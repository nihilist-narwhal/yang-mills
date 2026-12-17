"""Compare separated-time signs in the one-loop background and positive slice laws."""
import numpy as np
from check_response import responses, determinant


def weight(d, u):
    return (1-u/4)*(4+d-u/2-4*u/(d*(d+4)))


def separated_check():
    # Fourier transform and direct separated impulses on a long time circle.
    n = 28
    p = np.array([.67, .37, -.43])
    x = 4*np.sin(p/2)**2
    d, u = x.sum(), x[0]
    E = 2*np.arcsinh(np.sqrt(d)/2)
    s = 4*np.sin(np.pi*np.arange(2048)/2048)**2
    K = np.fft.ifft(s*responses(d, u, s)[0]).real
    for lag in (2, 3, 4):
        v = weight(d, u)*np.exp(-2*E*lag)
        assert abs(v-K[lag]) < 1e-13
        def difference(h):
            a, b = np.eye(n)[[0, lag]]*h
            return (determinant(p, a+b)+determinant(p, -a-b)
                    -determinant(p, a-b)-determinant(p, b-a))*n/(8*h**2)
        direct = (4*difference(.01)-difference(.02))/3
        print(f'lag {lag}: pair kernel {v:.9f}, finite cylinder {direct:.9f}')
        assert abs(direct-v) < 5e-8


def tail(L, lags):
    x = 4*np.sin(np.pi*np.arange(L)/L)**2
    # Sum a quadrant with multiplicities on the even spatial lattice.
    assert L % 2 == 0
    x = x[:L//2+1]
    count = np.full(len(x), 2)
    count[[0, -1]] = 1
    plane = (x[:, None]+x[None, :]).ravel()
    counts = np.outer(count, count).ravel()
    result = np.zeros(len(lags))
    for i, u in enumerate(x):
        mask = slice(int(i == 0), None)
        d = (plane+u)[mask]
        c = count[i]*counts[mask]*weight(d, u)
        E = 2*np.arcsinh(np.sqrt(d)/2)
        result += [c@np.exp(-2*n*E) for n in lags]
    return result*lags**3/L**3


def physical_check():
    # Exact two-exponential covariance. At r=.97 the tiny slow component
    # controls the radius. Its inverse has a simple negative pole residue.
    r = np.array([.97, .4])
    w = np.array([1e-3, 1-1e-3])
    a = (1-r)**2/r
    c = w*(1-r*r)/r
    root = c@a[::-1]/c.sum()
    pole = (root-a[0])*(root-a[1])/c.sum()
    assert a[0] < root < a[1] and pole < 0
    s = 4*np.sin(np.pi*np.arange(8192)/8192)**2
    K = 1/np.sum(c[:, None]/(s+a[:, None]), axis=0)
    h = np.fft.ifft(K).real
    eta = 2*np.arcsinh(np.sqrt(root)/2)
    J = -pole*np.exp(-eta*np.arange(1, 10001))/(2*np.sinh(eta))
    J[0] += 1/c.sum()
    assert np.max(abs(J[:200]+h[1:201])) < 1e-13
    print('physical J1,J2,J3', J[:3])
    for m in (.02, -np.log(r[0]), .0306):
        # Sum analytically. Even 10000 lags miss the threshold.
        assert m < eta
        total = (2*np.cosh(m)/c.sum()-pole/(2*np.sinh(eta))*(
            1/np.expm1(eta-m)+1/np.expm1(eta+m)))/h[0]
        print(f'm={m:.9f} weighted sum {total:.9f}')
        if m < .03:
            assert total < 1
        elif m > .0305:
            assert total > 1
        else:
            assert abs(total-1) < 1e-10
            partial = 2*J@np.cosh(m*np.arange(1, len(J)+1))/h[0]
            print('truncated at 10000', partial)
            assert abs(partial-.995633694) < 1e-8

    # A separate positive, finite hidden chain with a noisy slice reading.
    rng = np.random.default_rng(45)
    Q = rng.uniform(size=(6, 6))
    reading = np.linspace(-1, 1, 6)
    def transfer(y):
        return Q.T@(np.exp(-2*(reading-y)**2)[:, None]*Q)
    M = transfer(.2)
    vals, U = np.linalg.eigh(M)
    u, top = U[:, -1], vals[-1]
    score = Q.T@((4*(reading-.2)*np.exp(-2*(reading-.2)**2))[:, None]*Q)
    v = score@u/top
    v -= (u@v)*u
    for lag in (1, 2, 3):
        R = np.linalg.matrix_power(M/top, lag-1)
        def action(x, y):
            return -np.log(u@transfer(.2+x)@R@transfer(.2+y)@u)
        t = .00025
        mixed = (action(t, t)+action(-t, -t)-action(t, -t)-action(-t, t))/(4*t*t)
        print("slice mixed", lag, mixed, -v@R@v)
        assert abs(mixed+v@R@v) < 1e-7 and mixed < 0


if __name__ == '__main__':
    separated_check()
    lags = np.array([2, 4, 8, 16])
    observed = tail(256, lags)
    print('n^3 times separated coefficient at L=256', observed)
    assert abs(observed[-1]-11/(24*np.pi**2)) < .001
    physical_check()
