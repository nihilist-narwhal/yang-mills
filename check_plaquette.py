"""Two moving cuts on a single spatial SU(2) square in periodic time."""
from functools import lru_cache
import numpy as np
from scipy.special import ive


def experiment(beta, magnetic, n, half=12, x=1, step=1, delta=1):
    # Gauss-Chebyshev of the second kind. The square roots of the
    # Haar weights absorb the denominator in the conjugacy integral.
    theta = np.pi*np.arange(1,n+1)/(n+1)
    trace = np.cos(theta)
    i,j = theta[:,None],theta[None,:]
    electric = np.exp(beta*(np.cos(i-j)-1)) * (
        -np.expm1(-2*beta*np.sin(i)*np.sin(j)))
    half_weight = np.exp(magnetic*(trace-1)/2)
    square = electric@electric
    transfer = half_weight[:,None]*(square@square)*half_weight[None,:]
    eig = np.linalg.eigvalsh(transfer)
    transfer /= eig[-1]
    gap = -np.log(eig[-2]/eig[-1])
    if magnetic==0:
        assert abs(gap+4*np.log(ive(2,beta)/ive(1,beta))) < 2e-10

    @lru_cache(None)
    def power(k):
        assert k>=0
        return np.linalg.matrix_power(transfer,k)

    @lru_cache(None)
    def prediction(j,k,order):
        # Operator insertion at times 0, -delta, -2*delta.
        num = np.zeros_like(transfer)
        for idx,weight in enumerate(((1,), (1,-1),(1,-2,1))[order]):
            num += weight*((power(j+idx*delta)*trace) @ power(k-idx*delta))
        den = power(j+k)
        return np.divide(num,den,out=np.zeros_like(num),where=den>0)

    def joint(j,k):
        return power(j+k)*power(2*half-j-k).T

    def norm(j,k,order):
        return np.sum(joint(j,k)*prediction(j,k,order)**2)

    def loss(j,k,order,move_near):
        # Direct three-cut squared difference, common partition
        # function omitted. Avoid subtracting nearly equal norms.
        old = prediction(j,k,order)
        u,v = (j+step,k) if move_near else (j,k+step)
        new = prediction(u,v,order)
        back = power(2*half-j-k-step).T
        total = 0.
        for idx in range(n):
            if move_near:
                change = new-old[idx,:]
                weight = power(j+k)[idx,:]*power(step)[:,idx,None]
            else:
                change = new-old[:,idx,None]
                weight = power(j+k)[:,idx,None]*power(step)[idx,:]
            total += np.sum(change**2*weight*back)
        assert abs(total-(norm(j,k,order)-norm(u,v,order)))<2e-10
        return total

    y = half-x
    ratios = []
    for order in range(3):
        near = loss(x,y,order,True)
        far = loss(x+step,y-step,order,False)
        ratios.append(far/near)
        if order==0:
            law = joint(x,y)
            mean = (law*prediction(x,y,0)).sum(axis=0)/law.sum(axis=0)
            conditional = np.sum(law*(prediction(x,y,0)-mean)**2)
            q = 1-near/conditional
            assert 0<=q<=1
    return np.array([gap,q,*ratios])


if __name__=='__main__':
    print("beta magnetic half  gap  q_raw  far/near: raw, first, second")
    for beta in (32,128,512,2048):
        for magnetic in (0,4/beta):
            for half in ((12,96,768,6144) if beta==2048 and magnetic==0 else (12,)):
                low = experiment(beta,magnetic,192,half)
                high = experiment(beta,magnetic,240,half)
                assert max(abs(low-high))<1e-8
                print(f"{beta:4d} {magnetic:10g} {half:4d}",
                      *(f"{v:.8f}" for v in high))
