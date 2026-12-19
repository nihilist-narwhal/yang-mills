"""Independent check of E56's q = 695/681 (Claude). Vertex integrals recomputed from E[(1-s^2)^d s^(2m)],
s ~ U[-1,1] (Archimedes), and the junction reduction summed by brute force over all sheet bits."""
from fractions import Fraction as Fr
from itertools import product
import sympy as sp
s=sp.symbols('s')
def I(d,m): return Fr(str(sp.integrate((1-s**2)**d*s**(2*m),(s,-1,1))/2))
a=I(2,0); b=I(1,0)**2; c=I(1,1); d=I(1,0)*I(0,1)
print("a,b,c,d =",a,b,c,d, "  (E56: 8/15, 4/9, 2/15, 2/9)")
def total(connected):
    tot=Fr(0)
    for nA,r1,r2 in product((0,1),repeat=3):
        nB=1-nA if connected else nA                     # neutral paths each cross the seam once
        junction = a*a if r1==r2 else 2*b*b               # J and K': both returns on one sheet, or split (2 labelled assignments)
        eA = c if r1==nA else d                           # endpoint A: charged pass-through + neutral pair
        eB = c if r2==nB else d
        tot+=junction*eA*eB
    return tot
q=total(True)/total(False)
print("brute-force q =",q, "=",float(q), "  >1:",q>1)
print("closed form   =",(2*c*d*a*a+(c*c+d*d)*2*b*b)/((c*c+d*d)*a*a+2*c*d*2*b*b))
print("num-den == (2b^2-a^2)(c-d)^2 * (common factor):",(total(True)-total(False))/2, (2*b*b-a*a)*(c-d)**2)
