"""E61. Separate susceptibility from the directional residual and match length bins."""
import numpy as np


def analyze(pair,merge=1):
    beta=pair[0,2]
    moments=pair[:,5:8]
    hist=pair[:,8:].reshape(2,50//merge,merge,4).sum(2)
    n=hist[:,:,0]
    np.testing.assert_allclose(n.sum(1),pair[:,3])
    np.testing.assert_allclose(hist[:,:,1:].sum(1)/pair[:,3:4],moments,atol=1e-10)
    weight=np.min(n/pair[:,3:4],axis=0)
    cond=hist[:,:,1:]/np.maximum(n[:,:,None],1e-30)
    matched=(cond*weight[None,:,None]).sum(1)/weight.sum()
    def contrast(table):
        dm,t,p=table[1]-table[0]
        delta=-beta*dm
        rt=t+delta/2
        rp=p-delta
        np.testing.assert_allclose((2*t+p)/3,(2*rt+rp)/3,atol=1e-13)
        return [delta,t,p,rt,rp,(2*t+p)/3]
    return np.r_[contrast(moments),weight.sum(),contrast(matched)]


if __name__=='__main__':
    data=np.loadtxt('magnet.txt')
    print('H beta | shift perp parallel Rperp Rparallel B1 | overlap | matched shift perp parallel Rperp Rparallel trace')
    for H in (4,8,16):
        for b in (1.,1.5,2.,3.):
            rows=np.array([data[(data[:,0]==H)&(data[:,1]==w)&(data[:,2]==b)] for w in (H,2*H)])
            assert rows.shape==(2,8,208)
            p=rows.mean(1)
            z=analyze(p)
            jack=np.array([analyze((8*p-rows[:,i])/7) for i in range(8)])
            e=jack.std(0)*np.sqrt(7)
            print(H,b,*(f'{x:.4f}({y:.4f})' for x,y in zip(z,e)), 'coarser', round(analyze(p,2)[-1],4))
