"""Finite geometry and bridge checks for relative.md. No mass estimate."""
from itertools import combinations, product
from math import log, sqrt
import numpy as np
from scipy.special import xlogy
from check_cut import mul, inv

RAYS = (1, 2, 3, -1, -2, -3)
FACES = [(i, j) for i, j in combinations(RAYS, 2) if abs(i) != abs(j)]
EYE = np.eye(3)


def adj(q):
    return np.column_stack([mul(mul(q, (0, *v)), inv(q))[1:] for v in EYE])


def gram_completion(known):
    """Input only the given Gram entries. The rest are NaN."""
    core = [FACES.index(p) for p in [(1, 2), (1, 3), (2, 3)]]
    v = np.zeros((12, 3))
    v[core] = np.linalg.cholesky(known[np.ix_(core, core)])
    records = []
    for i in (1, 2, 3):
        a = [j for j in core if i in FACES[j]]
        b = [j for j, p in enumerate(FACES) if i in p and j not in core]
        x = v[a]
        normal = np.cross(*x)
        normal /= np.linalg.norm(normal)
        y = np.linalg.solve(x @ x.T, known[np.ix_(a,b)]).T @ x
        heights = known[np.ix_(b,b)] - y @ y.T
        k = np.argmax(np.diag(heights))
        h = heights[k]/sqrt(heights[k,k])
        records.append((b, y, np.outer(h, normal)))
    ix = [i for i,p in enumerate(FACES) if max(p) > 0]
    partial = known[np.ix_(ix, ix)]
    candidates = []
    for signs in product((-1,1),repeat=3):
        for s,(b,y,z) in zip(signs, records):
            v[b] = y+s*z
        err = np.nanmax(abs(v[ix] @ v[ix].T-partial))
        candidates.append((err,v.copy()))
    candidates.sort(key=lambda x: x[0])
    assert candidates[0][0] < 1e-7 and candidates[1][0] > 1e-7
    v = candidates[0][1]
    for j in range(12):
        if j in ix:
            continue
        a = [k for k in ix if np.isfinite(known[j,k])]
        assert len(a) == 4
        v[j] = np.linalg.lstsq(v[a],known[j,a],rcond=None)[0]
    return v, candidates[1][0]


def geometry(rng,n=5,bits=None):
    def measure(t):
        return t if bits is None else np.ldexp(np.rint(np.ldexp(t,bits)),-bits)
    pts = list(product(range(n),repeat=3))
    links = rng.normal(size=(n,n,n,3,4))
    links /= np.linalg.norm(links, axis=-1,keepdims=True)
    def step(x,i):
        y = list(x)
        y[abs(i)-1] = (y[abs(i)-1]+(1 if i>0 else -1))%n
        return tuple(y)

    def loop(x, seq, field=links):
        p = x
        q = (1.,0.,0.,0.)
        for i in seq:
            y = step(p,i)
            e = field[(*p,i-1)] if i>0 else inv(field[(*y,-i-1)])
            q = mul(q,e)
            p = y
        assert p == x
        return np.array(q)

    def read(x):
        squares = np.array([loop(x,(i,j,-i,-j)) for i,j in FACES])
        known = np.full((12,12),np.nan)
        scalars = measure(squares[:,0])
        np.fill_diagonal(known,1-scalars**2)
        for r in RAYS:
            rays = [(k,p[1] if p[0]==r else p[0],1 if p[0]==r else -1)
                    for k,p in enumerate(FACES) if r in p]
            for (i,a,s),(j,b,t) in combinations(rays,2):
                six = loop(step(x,r),(a,-r,-a,b,r,-b))[0]
                known[i,j] = known[j,i] = s*t*(measure(six)-scalars[i]*scalars[j])
        return squares, known

    bases, frames, squares = {}, {}, {}
    worst, gap = 0, 1.
    for x in pts:
        q, known = read(x)
        v, second = gram_completion(known)
        gap = min(gap, second)
        true = q[:,1:]
        worst = max(worst,np.max(abs(v@v.T-true@true.T)))
        bases[x], squares[x] = v, q
        frames[x] = np.linalg.lstsq(true,v,rcond=None)[0].T  # audit only

    def vec(x,r,s):
        p = (r,s)
        if p in FACES:
            return bases[x][FACES.index(p)]
        return -bases[x][FACES.index((s,r))]

    trans = {}
    for x in pts:
        for r in (1,2,3):
            y = step(x,r)
            dirs = [d for d in RAYS if abs(d)!=r]
            a = np.array([vec(x,r,d) for d in dirs])
            b = np.array([-vec(y,-r,d) for d in dirs])
            mat = np.linalg.lstsq(b,a,rcond=None)[0].T
            trans[x,r] = mat
            expected = frames[x] @ adj(links[(*x,r-1)]) @ frames[y].T
            worst = max(worst,np.max(abs(mat-expected)))
    # Resolve frame parity using just the reconstructed rotations.
    parity = {}
    for x in pts:
        hol = (trans[x,1] @ trans[step(x,1),2] @
               trans[step(x,2),1].T @ trans[x,2].T)
        scores = {s: np.linalg.norm(hol-adj((measure(squares[x][0,0]),*(s*bases[x][0]))))
                  for s in (-1,1)}
        parity[x] = min(scores,key=scores.get)
        worst = max(worst,min(scores.values()))
        assert parity[x]*np.linalg.det(frames[x])>.999999
    for (x,r),mat in trans.items():
        assert parity[x]*parity[step(x,r)]*np.linalg.det(mat)>.999999
    assert worst < 1.e-7
    def winding(field):
        return tuple(np.sign(loop((0,0,0),(r,)*n,field)[0]) for r in (1,2,3))
    labels = set()
    for signs in product((-1,1),repeat=3):
        twisted = links.copy()
        for x in pts:
            for j in range(3):
                if x[j] == n-1:
                    twisted[(*x,j)] *= signs[j]
        for x in pts:
            for i,j in combinations((1,2,3),2):
                seq = (i,j,-i,-j)
                # The full plaquettes agree, hence the pair readings agree too.
                assert np.array_equal(loop(x,seq),loop(x,seq,twisted))
        labels.add(winding(twisted))
    assert len(labels)==8
    print('Bits, sites, winding labels, worst error, closest wrong branch:',
          bits,len(pts),len(labels),worst,gap)


def entropy(p):
    return -np.sum(xlogy(p,p))


def bridge(rng, T=16):
    # Two quotient labels and three binary twists. Index by (q,g).
    d = 8
    k = rng.uniform(.04,.15,(2,2,d))
    k = (k+k.transpose(1,0,2))/2
    k[:,:,0] += [[4,.6],[.6,3]]
    K = np.array([[k[i//d,j//d,i%d ^ j%d] for j in range(2*d)] for i in range(2*d)])
    assert np.linalg.eigvalsh(K)[0]>0
    K /= np.linalg.eigvalsh(K)[-1]
    powers = [np.linalg.matrix_power(K,i) for i in range(T+1)]
    arc = [z[::d].reshape(2,2,d) for z in powers]  # fix starting lift zero
    q = [a.sum(axis=2) for a in arc]
    Z = np.trace(q[T])
    closure = np.trace(powers[T])/(d*Z)
    assert 1/d <= closure <= 1
    H = [0.]
    for n in range(1,T):
        H.append(sum(q[n][x,y]*q[T-n][y,x]/Z*entropy(arc[n][x,y]/q[n][x,y])
                     for x,y in product(range(2),repeat=2)))
    assert min(np.diff(H)) >= -1.e-12
    maxerr, top_rank, price = 0.,0,0.
    for m in (1,2,4):
        total = 0.
        for n in range(m,T):
            mi, cost = 0.,0.
            for x,y in product(range(2),repeat=2):
                # Joint weights of prefix endpoint z, prefix increment b
                # and final increment r in the open reference bridge.
                xor = np.bitwise_xor.outer(np.arange(d),np.arange(d))
                joint = np.vstack([arc[m][x,z,:,None]*arc[n-m][z,y][xor]
                                   for z in range(2)])
                assert np.allclose(joint.sum(axis=0),arc[n][x,y])
                joint /= joint.sum()
                marginal = joint.sum(axis=0)
                prefix = joint.sum(axis=1)
                wt = q[n][x,y]*q[T-n][y,x]/Z
                mi += wt*(entropy(prefix)+entropy(marginal)-entropy(joint))
                # Trial prediction for each marked prefix sign.
                prob = marginal*arc[T-n][y,x]/q[T-n][y,x]
                wt *= prob.sum()/closure
                prob /= prob.sum()
                read = (joint/marginal).reshape(2,d,d).sum(axis=0)
                A = np.linspace(-1,1,d) @ read
                cost += wt*(prob @ (A**2)-(prob @ A)**2)
                if n*2 == T:
                    cov = (read*prob) @ read.T - np.outer(read@prob,read@prob)
                    top_rank = max(top_rank,np.linalg.matrix_rank(cov,tol=1e-12))
            maxerr = max(maxerr,abs(mi-H[n]+H[n-m]))
            assert cost <= 2*mi/closure+1.e-12
            total += cost
        assert total <= 2*d*log(d)*m
        price = max(price,total)
    assert maxerr<1e-11 and top_rank==7
    print('Closure probability, rank, entropy identity error, max summed cost:',
          closure,top_rank,maxerr,price)


if __name__ == '__main__':
    rng = np.random.default_rng(93217)
    geometry(rng)
    bridge(rng)
    geometry(np.random.default_rng(93217),bits=44)
