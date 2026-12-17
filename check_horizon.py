"""Exact rational spectral control for horizon.md. No Wilson data."""
from fractions import Fraction as Q


def corr(j):
    return (1+Q(10**12-1, 2**j))/(10**12*(1+j)**8)


def drop(j):
    return corr(j)-corr(j+1)


def boundary(moment, shift, size):
    # LDL^T on (1/2 - x)x^shift against the chosen measure.
    seq = [moment(i+shift)/2-moment(i+shift+1) for i in range(2*size-1)]
    a = [[seq[i+j] for j in range(size)] for i in range(size)]
    for k in range(size):
        if a[k][k] < 0:
            # Construct the monic polynomial giving this negative pivot.
            u = [Q(0)]*k+[Q(1)]
            for i in reversed(range(k)):
                u[i] = -sum(a[i][j]*u[j] for j in range(i+1,k+1))/a[i][i]
            scale = sum(map(abs,u))
            violation = -sum(x*y*seq[i+j] for i,x in enumerate(u)
                             for j,y in enumerate(u))
            assert violation == -a[k][k]
            # Worst-case error sufficient to preserve sign, same bound per C_j.
            safe = violation/(scale**2*(3 if moment is drop else Q(3,2)))
            print(moment.__name__, 'shift', shift, 'first negative size', k+1,
                  'last time', 2*k+shift+1+int(moment is drop),
                  'sufficient abs error below', float(safe))
            return k+1
        assert a[k][k] > 0
        for i in range(k+1,size):
            p = a[i][k]/a[k][k]
            for j in range(k+1,size):
                a[i][j] -= p*a[k][j]
    raise AssertionError('No negative pivot')


if __name__ == '__main__':
    assert corr(0) == 1
    assert boundary(corr,0,13) == 13   # positivity through 12
    assert boundary(corr,1,12) == 12   # rejects time 24 without vacuum
    assert boundary(drop,1,13) == 13   # positivity through 12
    assert boundary(drop,0,13) == 13   # rejects time 26 with vacuum
    t = next(i for i in range(100) if drop(i+1)>drop(i)/2)
    assert t == 40
    print('First consecutive-drop violation needs time',t+2)
