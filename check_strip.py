"""Continuous-spin O(3) strips. SO(3)-invariant harmonic cutoff by total degree.
Usage: OPENBLAS_NUM_THREADS=1 python3 -B check_strip.py W K inner1 inner2 ...
K truncates the spatial generator before exponentiation. Inner degrees
truncate the resulting transfer. No angular mesh is used.
"""
from itertools import product
from math import sqrt
import sys
import numpy as np
from scipy import linalg, sparse, special


def tuples(w, k):
    if w == 0:
        yield ()
    else:
        for j in range(k+1):
            for rest in tuples(w-1, k-j):
                yield (j,)+rest


def triplets(entries, shape):
    i,j,v = zip(*entries)
    return sparse.coo_matrix((v,(i,j)),shape=shape).tocsr()


def sectors(w, k, parity, top):
    # One m=0 vector per copy of each integer irrep. Diagonalize J_-J_+
    # separately at each tuple of single-site degrees.
    labels, index, basis, degrees = [], {}, [[] for _ in range(top+1)], [[] for _ in range(top+1)]
    for js in tuples(w,k):
        if sum(js)%2 != parity:
            continue
        mm = [m for m in product(*(range(-j,j+1) for j in js)) if sum(m)==0]
        base = len(labels)
        raised, terms = {}, []
        for col,m in enumerate(mm):
            state = tuple(zip(js,m))
            index[state] = len(labels)
            labels.append(state)
            for i,(j,q) in enumerate(state):
                if q<j:
                    r = m[:i]+(q+1,)+m[i+1:]
                    terms.append((raised.setdefault(r,len(raised)),col,sqrt((j-q)*(j+q+1))))
        R = np.zeros((len(raised),len(mm)))
        for a,b,value in terms:
            R[a,b] = value
        ev,U = np.linalg.eigh(R.T@R)
        for c,x in enumerate(ev):
            l = round((sqrt(1+4*max(0,x))-1)/2)
            assert abs(x-l*(l+1))<1e-8
            if l<=top:
                t = len(degrees[l])
                degrees[l].append(js)
                basis[l].extend((base+i,t,v) for i,v in enumerate(U[:,c]) if abs(v)>1e-13)
    # Matrix elements of z, sin(theta) exp(+/-i phi).
    def mult(j,m,q):
        if q==0:
            yield (j+1,m),sqrt(((j+1)**2-m*m)/((2*j+1)*(2*j+3)))
            if abs(m)<j:
                yield (j-1,m),sqrt((j*j-m*m)/((2*j+1)*(2*j-1)))
        else:
            b = j+q*m
            yield (j+1,m+q),-q*sqrt((b+1)*(b+2)/((2*j+1)*(2*j+3)))
            if j>0 and b<=2*j-2:
                yield (j-1,m+q),q*sqrt((2*j-b)*(2*j-b-1)/((2*j+1)*(2*j-1)))

    def bonds():
        for col,s in enumerate(labels):
            for i in range(w):
                j=(i+1)%w
                for q in (-1,0,1):
                    for a,va in mult(*s[i],q):
                        for b,vb in mult(*s[j],-q):
                            r=list(s)
                            r[i],r[j]=a,b
                            row=index.get(tuple(r))
                            if row is not None:
                                yield row,col,va*vb/(1+abs(q))

    X=triplets(bonds(),(len(labels),len(labels)))
    assert sparse.linalg.norm(X-X.T)<1e-9
    for l in range(top+1):
        if not degrees[l]:
            continue
        U=triplets(basis[l],(len(labels),len(degrees[l])))
        B=X@U
        A=U.T@B
        assert sparse.linalg.norm(B-U@A)<1e-8
        yield l,np.array(degrees[l]),A.toarray()


def solve(w,k,inners,top=4):
    betas=[.2,.6,1.,1.5,2.,4.]
    out={(b,c):[[] for _ in range(top+1)] for b in betas for c in inners}
    for parity in (0,1):
        for l,js,A in sectors(w,k,parity,top):
            x,U=linalg.eigh(A,check_finite=False)
            for b in betas:
                t=special.spherical_in(np.arange(k+1),b)
                d=np.sqrt(np.prod(t[js]/t[0],axis=1))
                for c in inners:
                    mask=js.sum(axis=1)<=c
                    if not mask.any():
                        continue
                    M=(d[mask,None]*U[mask])*np.exp(.5*b*(x-w))
                    ev=linalg.eigvalsh(M@M.T,check_finite=False)
                    assert ev[0]>-1e-11*ev[-1]
                    out[b,c][l].extend(np.maximum(0,ev))
    print('W K inner beta H | ground E/x[1:4] | ground slopes | thermal slopes | purities[0:4]')
    for (b,c),values in out.items():
        root=max(values[0])
        spec=[np.array(row)/root for row in values]
        E=-np.log([max(row) for row in spec])
        x=np.arange(top+1)*np.arange(1,top+2)
        for H in sorted({w/2,w,4}):
            z=np.array([(row**H).sum() for row in spec])
            p=np.array([(row**(2*H)).sum() for row in spec])/z**2
            vals=[E[1:]/x[1:],np.diff(E)/np.diff(x),-np.diff(np.log(z))/np.diff(x),p]
            print(w,k,c,b,H,*( ' '.join(f'{a:.8f}' for a in v) + ' |' for v in vals),flush=True)


if __name__=='__main__':
    solve(int(sys.argv[1]),int(sys.argv[2]),list(map(int,sys.argv[3:])))
