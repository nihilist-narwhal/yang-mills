"""Claude, 2026-12-18. Run from anywhere: python3 neon/stoploss_check.py"""
# Neon idea 1 tested on E59's exact cold-limit law (3), not a Gaussian-mixture approximation.
import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
import numpy as np
from scipy.special import roots_legendre
from check_aligned import modes, cold
def stoploss(L,h=.5):
    g,d,s=modes(L,2)-modes(L,1)
    u,w=roots_legendre(100); v=1-u*u
    a=(3*u*u-1)*g-(1+u*u)*d/2-u*u*s; b=h*h+2*v
    t=np.arange(.0025,16,.005)[:,None]
    phi=np.exp(-t*t/(2*b))/np.sqrt(2*np.pi*b)
    dS=(phi*(a-v/(12*L*L)*(t*t/b**2-1/b)))@(w/2)       # integral of the tail difference from t to infinity
    signed=2*.005*dS.sum(); pos=2*.005*np.maximum(dS,0).sum()
    return signed,pos
for L in [2,3,4,8,16,32,64]:
    s1,p1=cold(L); s2,p2=stoploss(L)
    print(f"L={L:3d}  signed {s1:+.5f} / {s2:+.5f}   E59 tail bound {p1:.5f}   stop-loss bound {p2:.5f}   ratio {p2/p1:.3f}")
