"""Exact sheet sums for the counterexamples to coefficientwise domination.
Edges are labelled copies. Base factorials cancel in every ratio.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, prod


@lru_cache(None)
def moment(d,m):
    return Q(2**d * factorial(d)*prod(range(1,2*m,2)),
             prod(range(1,2*d+2*m+2,2)))


def paths(L=5, active=False, copies=1):
    # Two directed bonds J -> K and a pair of charged return arcs.
    J,K=(2,1),(2,2)
    A,B=(1,1),(3,2)
    lifts=[
        ('c',[J,K]), ('c',[J,K]),
        ('c',[K,(1,2),A,J]), ('c',[K,B,(3,1),J]),
        ('n',[A,(1,0)]+[(1,j) for j in range(L-1,3,-1)]
          +[(2,4),(3,4),(4,4),(4,3),(4,2),B]),
        ('n',[A,(0,1),(0,0)]+[(0,j) for j in range(L-1,2,-1)]
          +[(1,3),(2,3),(3,3),B])]
    assert 5*copies<=L
    lifts=[(c,[(x+k*5,y) for x,y in p]) for k in range(copies) for c,p in lifts]
    if active:
        assert L>=6
        lifts.append(('c',[(i%L,5) for i in range(L+1)]))
    return lifts


def sheets(L,paths,swap):
    # Independently enforce each vertex constraint, contracting the
    # labelled sheet bits at the vertices. No formula for q is assumed.
    inc=defaultdict(list)
    for color,path in paths:
        for u,v in zip(path,path[1:]):
            assert all(0<=c<L for c in (*u,*v))
            assert sum(min(abs(a-b),L-abs(a-b)) for a,b in zip(u,v))==1
            key=sum(map(len,inc.values()))//2
            inc[u].append((key,'out' if color=='c' else 'n',0))
            inc[v].append((key,'in' if color=='c' else 'n',int(swap and abs(u[1]-v[1])==L-1)))
    assigned={}
    def evaluate(todo):
        if not todo:
            return Q(1)
        def score(v):
            known=sum(e in assigned for e,_,_ in inc[v])
            return known,-len(inc[v])
        v=max(todo,key=score)
        free=[e for e,_,_ in inc[v] if e not in assigned]
        total=Q(0)
        for mask in range(1<<len(free)):
            for j,e in enumerate(free):
                assigned[e]=(mask>>j)&1
            counts=Counter((assigned[e]^t,c) for e,c,t in inc[v])
            if all(counts[s,'out']==counts[s,'in'] and counts[s,'n']%2==0
                   for s in (0,1)):
                total+=prod(moment(counts[s,'out'],counts[s,'n']//2)
                            for s in (0,1))*evaluate(todo-{v})
        for e in free:
            assigned.pop(e)
        return total
    return evaluate(set(inc))


def ratio(L,paths):
    return sheets(L,paths,True)/sheets(L,paths,False)


if __name__=='__main__':
    A,B=moment(2,0),moment(1,0)**2
    a,b=moment(1,1),moment(1,0)*moment(0,1)
    q=(2*a*b*A*A+2*B*B*(a*a+b*b))/(A*A*(a*a+b*b)+4*B*B*a*b)
    assert q==Q(695,681)
    for L in (5,6,7,10):
        r=ratio(L,paths(L))
        assert r==q
        print('L',L,'q',r)
    for L in (6,7,8):
        r=ratio(L,paths(L,True))
        assert r==q
        print('active',L,r)
    assert ratio(10,paths(10,True,2))==q**2
    print('active pair',q**2)
    L=5
    ring=[(0,i%L) for i in range(L+1)]
    assert ratio(L,[('c',ring)])==0
    both=ratio(L,[('c',ring),('c',ring[::-1])])
    print('opposite rings',both)
