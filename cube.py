"""Wilson SU(2) on the six faces of one cube. IID rejection sampling."""
import numpy as np


def mul(a,b):
    x,u = a[..., :1],a[..., 1:]
    y,v = b[..., :1],b[..., 1:]
    return np.concatenate((x*y-(u*v).sum(-1,keepdims=True),
                           x*v+y*u+np.cross(u,v)),axis=-1)


def inv(a):
    return a*np.array([1.,-1.,-1.,-1.])


def power(q,t):
    norm = np.linalg.norm(q[...,1:],axis=-1,keepdims=True)
    alpha = np.arctan2(norm,q[...,:1])*t
    return np.concatenate((np.cos(alpha),q[...,1:]*np.sin(alpha)/norm),axis=-1)


def wilson(beta,n,rng):
    # z=beta*(1-s) has density proportional to exp(-z)*sqrt(z*(2*beta-z)).
    accepted = []
    count = 0
    while count<n:
        z = rng.gamma(1.5,1.,int((n-count)*1.12)+32)
        z = z[rng.random(len(z))**2 < 1-z/(2*beta)]
        accepted.append(z)
        count += len(z)
    t = np.concatenate(accepted)[:n]/beta
    v = rng.normal(size=(n,3))
    v /= np.linalg.norm(v,axis=1,keepdims=True)
    return np.column_stack((1-t,np.sqrt(t*(2-t))[:,None]*v))


def iid(beta,n,rng):
    # Independent first five faces, accept by the sixth.
    samples = []
    count = 0
    while count<n:
        batch = min(24000, int(16*(n-count))+128)
        z = wilson(beta,5*batch,rng).reshape(batch,5,4)
        y = inv(z[:,0])
        g = z[:,1:].copy()
        for i in range(1,4):
            g[:,i] = mul(g[:,i-1],g[:,i])
        keep = np.log(rng.random(batch)) < beta*((g[:,-1]*y).sum(1)-1)
        samples.append(np.concatenate((y[:,None],g),axis=1)[keep])
        count += keep.sum()
    return np.concatenate(samples)[:n]


def move(g,y,z,mode):
    if mode=='raw':
        return g
    a = (np.arange(1,5)/5)[None,:,None]
    if mode=='left':
        return mul(mul(power(z[:,None],a),inv(power(y[:,None],a))),g)
    l = mul(power(z[:,None],a/2),inv(power(y[:,None],a/2)))
    r = mul(inv(power(y[:,None],a/2)),power(z[:,None],a/2))
    return mul(mul(l,g),r)


def energy(g,y):
    return g[:,0,0]+(g[:,1:]*g[:,:-1]).sum((1,2))+(g[:,-1]*y).sum(1)


def run(beta,n,rng):
    pair = iid(beta,2*n,rng)
    y,z = pair[:n,0],pair[n:,0]
    g,h = pair[:n,1:],pair[n:,1:]
    old = energy(g,y)+energy(h,z)
    out=[]
    for mode in ('raw','left','symmetric'):
        g1,h1 = move(g,y,z,mode),move(h,z,y,mode)
        assert np.max(np.abs(move(g1,z,y,mode)-g))<1.e-12
        delta = beta*(energy(g1,z)+energy(h1,y)-old)
        reject = -np.expm1(np.minimum(delta,0))
        out.append((reject.mean(),reject.std(ddof=1)/np.sqrt(n)))
    return out


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--pairs',type=int,default=20000)
    parser.add_argument('--seed',type=int,default=3291)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    print('beta,raw,se_raw,left,se_left,symmetric,se_symmetric,beta_times_symmetric')
    for beta in (8,16,32,64,128,256,512):
        values = run(beta,args.pairs,rng)
        print(beta,*('%.8f'%x for p in values for x in p),
              '%.8f'%(values[-1][0]*beta),sep=',',flush=True)
