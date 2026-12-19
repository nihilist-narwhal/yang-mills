"""Independent recomputation of E53 (1): lim_{beta->0} p_l(H) = b_l(2H)/b_l(H)^2,
b_l(t) = [z^l] (sum_j z^j / ((2j+1)!!)^t)^W  (exact fractions, Claude)."""
from fractions import Fraction as Fr
def dfact(n):
    r=1
    while n>1: r*=n; n-=2
    return r
def b(l,t,W):
    base=[Fr(1,dfact(2*j+1)**t) for j in range(l+1)]
    poly=[Fr(1)]+[Fr(0)]*l
    for _ in range(W):
        poly=[sum(poly[i]*base[k-i] for i in range(k+1)) for k in range(l+1)]
    return poly[l]
for W,H,l1,l2,e1,e2 in [(3,4,2,3,.265622,.343296),(4,4,3,4,.135297,.164032),(8,4,6,7,.006179,.006373)]:
    p=[b(l,2*H,W)/b(l,H,W)**2 for l in (l1,l2)]
    print(f"W={W} H={H}: p_{l1}->{float(p[0]):.6f} (E53 {e1}), p_{l2}->{float(p[1]):.6f} (E53 {e2}), increase: {p[1]>p[0]}")
