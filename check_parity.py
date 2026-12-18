"""Analysis of the independent E57 samples and the low-temperature limit."""
import numpy as np
from check_columns import stiffness


def gap_limit(L):
    x=np.sin(np.pi*np.arange(L)/L)[:,None]**2
    q=2*np.pi*np.arange(L)/L
    y=np.sin(q/2)**2
    c,s=np.cos(np.pi/L),np.sin(np.pi/L)
    x=x[1:]
    p=1/(x+y)
    a=1/(x+c*y)
    b=(1/(x+c*y+s*np.sin(q)/2)+1/(x+c*y-s*np.sin(q)/2))/2
    result=(x*(a+b-2*p)+x*(1-x)*(a*b-p*p)).sum()/(3*L*L)
    return result


def analyze(data):
    r=data[4]
    plus,minus,wide=map(stiffness,data[5:].reshape(3,-1))
    delta=plus-minus
    step1=-r*r*delta/(1+r*r)
    gain=wide/2-plus
    return np.r_[r,delta,step1,gain-step1,gain,data[27:29]/data[6:8]]


if __name__=='__main__':
    for L in (2,3,4,6,8,16,32,64,128):
        print('Y+ - Y- fixed-size limit',L,gap_limit(L))
    np.testing.assert_allclose(gap_limit(2),1/12)
    import sys
    rows=np.loadtxt(sys.argv[1] if len(sys.argv)>1 else 'parity_samples.txt')
    print('L beta | r | Y+ - Y- | matched | residual | gain | charge ratios 1,2')
    for L,b in sorted(set(map(tuple,rows[:,:2]))):
        group=rows[(rows[:,0]==L)&(rows[:,1]==b)]
        if len(group)!=8:
            continue
        values=analyze(group.mean(0))
        delete=np.array([analyze(np.delete(group,i,0).mean(0)) for i in range(8)])
        errors=delete.std(axis=0)*np.sqrt(7)
        assert values[1]>0
        if L==2:
            exact=2*b/3*(1/np.tanh(2*b)-1/(2*b))
            obs=stiffness(group.mean(0)[26:47])
            np.testing.assert_allclose(obs,exact,atol=.008)
        print(int(L),b,*(f'{v:+.6f}({e:.6f})' for v,e in zip(values,errors)))
