"""Exact XY twist ratio r_L = Z(pi)/Z(0) on an L x L torus by a Fourier-basis transfer matrix (Claude).
Rows of L rotors in the angular-momentum basis |m_1..m_L>, |m_x| <= M. Vertical bonds are diagonal:
prod_x I_{m_x}(beta). Horizontal bond x -> x+1 with twist A: sum_k I_k(beta) e^{-ik A} moves m_x -> m_x - k,
m_{x+1} -> m_{x+1} + k. Total charge Q is conserved, so Z = sum_Q Tr_Q (D^1/2 H D^1/2)^L."""
import numpy as np, itertools, sys
from scipy.special import ive
def logZ(L,beta,alpha,M):
    ms=np.arange(-M,M+1); Ik=lambda k: ive(np.abs(k),beta)          # e^{-beta} scaled; common factor cancels in ratios
    states=np.array(list(itertools.product(ms,repeat=L)))
    Q=states.sum(1); total=-np.inf
    for q in np.unique(Q):
        S=states[Q==q]; n=len(S); index={tuple(s):i for i,s in enumerate(S)}
        H=np.eye(n)
        for x in range(L):
            y=(x+1)%L; A=alpha if x==L-1 else 0.0
            B=np.zeros((n,n))
            for i,s in enumerate(S):
                for k in range(-2*M,2*M+1):
                    t=s.copy(); t[x]-=k; t[y]+=k
                    if abs(t[x])>M or abs(t[y])>M: continue
                    j=index.get(tuple(t))
                    if j is not None: B[j,i]+=Ik(k)*np.cos(k*A)          # alpha in {0,pi}: e^{-ikA} is real
            H=B@H
        d=np.sqrt(np.prod(Ik(S),axis=1)); T=d[:,None]*H*d[None,:]
        ev=np.linalg.eigvalsh((T+T.T)/2)
        with np.errstate(divide='ignore'):
            part=np.log(np.abs(np.sum(ev**L))) if np.sum(ev**L)>0 else -np.inf
        total=np.logaddexp(total,part)
    return total
if __name__=="__main__":
    L=int(sys.argv[1]); Ms=[int(m) for m in sys.argv[2].split(',')]
    for beta in [float(b) for b in sys.argv[3:]]:
        vals=[logZ(L,beta,np.pi,M)-logZ(L,beta,0.0,M) for M in Ms]
        print(f"L={L} beta={beta}: log r_L =", "  ".join(f"(M={M}) {v:.6f}" for M,v in zip(Ms,vals)),flush=True)
