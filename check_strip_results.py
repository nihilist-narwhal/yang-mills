"""Check the E53 tables, the two gluing orders and the 3D control."""
from pathlib import Path
import numpy as np
from check_helicity import spectrum


def read():
    data={}
    for line in Path('strip_spectra.txt').read_text().splitlines():
        if line.startswith('W '):
            continue
        fields,ground,thermal,purity,_ = line.split('|')
        w,k,c,b,h,*ratios = map(float,fields.split())
        g,u,p = [np.fromstring(s,sep=' ') for s in (ground,thermal,purity)]
        x=np.arange(5)*np.arange(1,6)
        np.testing.assert_allclose(np.diff(x*np.r_[0.,ratios])/np.diff(x),g,atol=3e-8)
        assert np.all((p>0)&(p<=1))
        data[w,k,c,b,h]=g,u,p
    return data


def cube(t,m):
    x=np.sin(np.pi*np.arange(t)/t)[:,None,None]**2
    y=np.sin(np.pi*np.arange(m)/m)**2
    a=x+y[None,:,None]+y[None,None,:]
    a[0,0,0]=1
    return (2*x/a+x*(1-x)/a**2).mean()/3


if __name__=='__main__':
    rows=read()
    for b in (1.,1.5):
        g,u,p=rows[4,11,9,b,2]
        v=rows[4,11,9,b,4][1]/2
        np.testing.assert_allclose(v,u-.5*np.diff(np.log(p))/np.arange(2,10,2),atol=2e-8)
        assert np.all(np.diff(g)<0) and np.all(np.diff(p)<0)
        s=np.maximum.accumulate(u[::-1])[::-1]
        assert u[0]<u[1] and np.all(s<=v)
        print('W=4, beta',b,'prefix slopes',s,'cold',v)
    g,u,p=rows[3,16,14,1.,3]
    assert np.all(np.diff(g)<0) and np.all(np.diff(p)<0)
    print('L  widen-first  lengthen-second  lengthen-first  widen-second')
    for L in (2,3,4,8,64,512):
        a,b,c,d=[spectrum(*pair) for pair in ((L,L),(L,2*L),(2*L,L),(2*L,2*L))]
        if L in (2,3):
            np.testing.assert_allclose(b-a,{2:-1/72,3:-3/392}[L])
        print(L,*(f'{x:+.7f}' for x in (b-a,d-b,c-a,d-c)))
    for L in (4,8,16,32):
        print('3D normalized loss',L,cube(2*L,2*L)-cube(L,2*L))
