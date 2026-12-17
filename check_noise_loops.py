"""Noisy spatial SU(2) loop decoder. Synthetic weak links, no Wilson sampling."""
from itertools import combinations, product
import numpy as np
from check_relative import FACES, RAYS

def mult(x, y):
    a,b = x[..., :1],y[..., :1]
    u,v = x[..., 1:],y[..., 1:]
    return np.concatenate((a*b-(u*v).sum(-1,keepdims=True),
                           a*v+b*u+np.cross(u,v)),axis=-1)


def tr(a):
    return a.swapaxes(-1,-2)


def det_sign(a):
    return np.where(np.linalg.det(a) >= 0, 1., -1.)


def unit(v):
    return v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-14)


def field(n, eps, rng):
    # Flat periodic coordinates. Links live on positive directed edges.
    m = n**3
    s = np.arange(m).reshape(n,n,n)
    nb = {r:np.roll(s,-np.sign(r),axis=abs(r)-1).ravel() for r in RAYS}
    x = rng.normal(size=(m,3,3))
    t = eps*np.linalg.norm(x,axis=-1,keepdims=True)
    u = np.concatenate([np.cos(t),np.sin(t)*unit(x)],axis=-1)
    def link(r):
        if r>0:
            return u[:,r-1]
        return u[nb[r],-r-1]*[1,-1,-1,-1]
    q = []
    for i,j in FACES:
        a = mult(link(i),link(j)[nb[i]])
        b = mult(link(j),link(i)[nb[j]])
        q.append(mult(a,b*[1,-1,-1,-1]))
    return nb,np.stack(q,axis=1)


def face(r,d):
    if (r,d) in FACES:
        return FACES.index((r,d)),1
    return FACES.index((d,r)),-1


def orth(r):
    return [d for d in RAYS if abs(d)!=abs(r)]


def read(nb,q,eps):
    # Store normalized deficits (1-Q)/eps^2, using squared distances
    # for accuracy. Each square or edge-pair has ONE noise coordinate.
    values, ids, pairs = [], {}, {}
    m = len(q)
    def record(v):
        idx = len(values)
        values.append(v)
        return np.arange(m)*21+idx
    for i,j in combinations((1,2,3),2):
        a = q[:,FACES.index((i,j))]
        ids[i,j] = record(.5*((a-[1,0,0,0])**2).sum(-1)/eps**2)
    for r in (1,2,3):
        def based(d):
            k,s = face(r,d)
            return q[:,k]*[1,s,s,s]
        for d,e in combinations(orth(r),2):
            pairs[r,d,e] = record(.5*((based(d)-based(e))**2).sum(-1)/eps**2)
    sq = []
    for i,j in FACES:
        loc = np.arange(m)
        for r in (i,j):
            if r<0:
                loc = nb[r][loc]
        sq.append(ids[tuple(sorted((abs(i),abs(j))))][loc])
    sq = np.stack(sq,axis=1)
    links = []
    for r in RAYS:
        for d,e in combinations(orth(r),2):
            i,a = face(r,d)
            j,b = face(r,e)
            ref = pairs[abs(r),d,e]
            links.append((i,j,a*b,ref if r>0 else ref[nb[r]]))
    def gram(y):
        p = y[sq]
        g = np.full((m,12,12),np.nan)
        k = np.arange(12)
        g[:,k,k] = p*(2-eps**2*p)
        for i,j,s,h in links:
            g[:,i,j] = g[:,j,i] = s*(p[:,i]+p[:,j]-y[h]-eps**2*p[:,i]*p[:,j])
        return g
    assert len(values)==21
    return np.stack(values,axis=1).ravel(),gram


def frames(g):
    # Noisy version of check_relative. Use a fixed first mixed face per ray.
    core = [FACES.index(p) for p in [(1,2),(1,3),(2,3)]]
    v = np.zeros((len(g),12,3))
    w,b = np.linalg.eigh(g[:,core][:,:,core])
    v[:,core] = b*np.sqrt(np.maximum(w,1e-12))[:,None,:]
    v *= det_sign(v[:,core])[:,None,None]
    choices = []
    for i in (1,2,3):
        a = [j for j in core if i in FACES[j]]
        h = [j for j,p in enumerate(FACES) if i in p and j not in core]
        x = v[:,a]
        z = unit(np.cross(x[:,0],x[:,1]))
        y = g[:,h][:,:,a] @ np.linalg.pinv(tr(x))
        r = g[:,h][:,:,h]-y@tr(y)
        height = r[:,:,0]/np.sqrt(np.maximum(r[:,0,0],1e-12))[:,None]
        choices.append((h,y,height[:,:,None]*z[:,None,:]))
    ix = [j for j,p in enumerate(FACES) if max(p)>0]
    pairs = [(i,j) for i,j in combinations(ix,2)
             if any(r<0 for r in set(FACES[i]) & set(FACES[j]))]
    best = np.full(len(g),np.inf)
    out = v.copy()
    for signs in product((-1,1),repeat=3):
        for sign,(h,y,z) in zip(signs,choices):
            v[:,h] = y+sign*z
        err = sum(((v[:,i]*v[:,j]).sum(1)-g[:,i,j])**2 for i,j in pairs)
        pick = err<best
        out[pick] = v[pick]
        best[pick] = err[pick]
    for j in set(range(12))-set(ix):
        a = [k for k in ix if set(FACES[j]) & set(FACES[k])]
        out[:,j] = (np.linalg.pinv(out[:,a]) @ g[:,a,j,None])[...,0]
    return out


def decode(nb,g):
    v = frames(g)
    def vec(r,d):
        i,s = face(r,d)
        return s*v[:,i]
    t = {}
    for i in (1,2,3):
        a = np.stack([vec(i,d) for d in orth(i)],axis=1)
        b = -np.stack([vec(-i,d) for d in orth(i)],axis=1)[nb[i]]
        u,_,w = np.linalg.svd(tr(a)@b)
        t[i] = u@w
    h = t[1]@t[2][nb[1]]@tr(t[1][nb[2]])@tr(t[2])
    skew = h-tr(h)
    axial = skew[:,[2,0,1],[1,2,0]]
    a = vec(1,2)
    score = (axial*a).sum(1)/(4*np.maximum((a*a).sum(1),1e-12))
    return score,{i:det_sign(t[i]) for i in t}


def sync(nb,edges):
    # One spanning tree, rooted at site 0.
    sig = np.zeros(len(nb[1]))
    sig[0] = 1
    for i in (1,2,3):
        for _ in range(round(len(sig)**(1/3))-1):
            ix = np.flatnonzero((sig!=0) & (sig[nb[i]]==0))
            sig[nb[i][ix]] = sig[ix]*edges[i][ix]
    assert np.all(sig!=0)
    return sig


def test():
    rng = np.random.default_rng(8329)
    eps = 1e-7
    n = 8
    nb,q = field(n,eps,rng)
    y,gram = read(nb,q,eps)
    true = q[:,:,1:]/eps
    chi = det_sign(true[:,[FACES.index(p) for p in [(1,2),(1,3),(2,3)]]])
    g = gram(y)
    assert np.nanmax(np.abs(g-true@tr(true)))<1e-11
    score,edges = decode(nb,g)
    assert np.all(sync(nb,edges)==chi*chi[0])
    print('clean signed score / epsilon quantiles',
          np.quantile(chi*score/eps,[0,.5,1]))
    assert np.mean(chi*score>0)>.99
    # A blind control. Distinct globally reversed Lie potentials have
    # nearly identical readings but opposite handedness at this vertex.
    other = np.random.default_rng(8329)
    nb2,q2 = field(n,-eps,other)
    reverse,_ = read(nb2,q2,eps)
    core = [FACES.index(p) for p in [(1,2),(1,3),(2,3)]]
    assert det_sign(q2[0,core,1:]) == -chi[0]
    coarse = np.random.default_rng(8329)
    nb3,q3 = field(n,2*eps,coarse)
    nb4,q4 = field(n,-2*eps,np.random.default_rng(8329))
    ratio = 4*np.linalg.norm(read(nb3,q3,2*eps)[0]-read(nb4,q4,2*eps)[0])/np.linalg.norm(y-reverse)
    print('reversal distance ratio at double amplitude',ratio)
    assert abs(ratio-8)<.001
    for c in (1.,5.,20.):
        # tau=c*epsilon on the normalized deficit, sigma=c*epsilon^3.
        # Pilot weights estimate score noise from jitter, using no truth.
        tau = np.sqrt(2)*c*eps
        pilot = y+rng.normal(size=y.shape)*tau
        sign = sync(nb,decode(nb,gram(pilot))[1])
        def jitter(z):
            return decode(nb,gram(z+tau*rng.normal(size=y.shape)))[0]/eps
        var = np.var([jitter(pilot) for _ in range(12)],axis=0)
        wt = 1/(var+.01)
        trials = np.stack([jitter(y) for _ in range(96)])
        pooled = trials@(sign*wt)*chi[0]/wt.sum()
        robust = np.clip(trials,-10*c,10*c)@(sign*wt)*chi[0]/wt.sum()
        print('c',c,'pilot sign errors',np.sum(sign!=chi*chi[0]),
              'single success %.4f pooled %d/96 mean %.3f sd %.3f' %
              (np.mean(trials*chi>0),np.sum(pooled>0),pooled.mean(),pooled.std()),
              'clipped %d/96 largest raw term %.3f' %
              (np.sum(robust>0),np.max(np.abs(trials*wt))/wt.sum()))

        # Sensitivity to pilot choice with the SAME field and held-out trials.
        rerun = np.random.default_rng(617)
        results = []
        for _ in range(8):
            pilot = y+tau*rerun.normal(size=y.shape)
            ps,pe = decode(nb,gram(pilot))
            sign = sync(nb,pe)
            boots = [decode(nb,gram(pilot+tau*rerun.normal(size=y.shape)))[0]/eps
                     for _ in range(12)]
            wt = 1/(np.var(boots,axis=0)+.01)
            raw = trials@(sign*wt)*chi[0]
            clipped = np.clip(trials,-10*c,10*c)@(sign*wt)*chi[0]
            # Veto a pilot with an implausible absolute loop closure
            # relative to its own estimated standard deviation.
            safe = wt*(np.abs(ps/eps)*np.sqrt(wt)<5.)
            gated = np.clip(trials,-10*c,10*c)@(sign*safe)*chi[0]
            # Use redundant paths. Relax the edge signs on the full torus.
            s = sign.copy()
            for _ in range(32):
                h = sum(pe[i]*s[nb[i]]+(pe[i]*s)[nb[-i]] for i in (1,2,3))
                s = (s+h)/7
            s = np.where(s*s[0]>=0,1.,-1.)
            capped = np.minimum(wt,np.quantile(wt,.95))
            relaxed = np.clip(trials,-10*c,10*c)@(s*wt)*chi[0]
            smoothed = np.clip(trials,-10*c,10*c)@(s*capped)*chi[0]
            results.append((np.sum(sign!=chi*chi[0]),np.sum(raw>0),np.sum(clipped>0),
                            np.sum(gated>0),np.sum(s!=chi*chi[0]),np.sum(relaxed>0),np.sum(smoothed>0)))
        print("8 fresh pilots (alignment errors, raw, clipped, gated, relaxed errors, relaxed, relaxed + capped)",np.array(results).tolist())


if __name__ == '__main__':
    test()
