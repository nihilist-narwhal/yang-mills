"""Exact finite controls for adaptive.md. No Wilson source estimate tested."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

SIGNS = (-1, 1)


def exact_game():
    # At a fixed seam bit s there is a hidden common sign c with mean s/2.
    # Five raw answers have conditional means alpha[i]*c, then pass BSCs.
    alpha = [F(i, 20) for i in (1, 4, -2, 3, -4)]
    eta = F(3, 5)
    n = len(alpha)
    queries = range(n)
    conflicts = lambda i, j: abs(i-j) <= 1
    limit = 3
    # Raw x has reference probability Haar (counting probability) 1/2,
    # giving conditional density 1+alpha[i]*x*c and marginal density 1.
    def M(s, future, path):
        return sum((1+s*c*F(1,2))/2 *
                   prod(alpha[j]*x*c for j,x in future) *
                   prod(1+eta*y*alpha[j]*c for j,y in path) for c in SIGNS)

    def choose(path):
        valid = [i for i in queries if all(not conflicts(i,j) for j,_ in path)]
        if not valid or len(path) == limit:
            return None
        if not path:
            return 0
        return valid[0] if path[-1][1]>0 else valid[-1]

    def brute(s, path):
        # Enumerate ALL hidden raw configurations independently of the recursion.
        return sum((1+s*c*F(1,2))/2 *
                   prod((1+alpha[j]*z[j]*c)/2 for j in queries) *
                   prod((1+eta*y*z[j])/2 for j,y in path)
                   for z in product(SIGNS,repeat=n) for c in SIGNS)

    checks = 0
    stats = []
    paths = []
    def visit(path):
        nonlocal checks
        action = choose(path)
        if action is None:
            paths.append(path)
            ref = F(1,2)**len(path)
            for s in SIGNS:
                likelihood = M(s,(),path)
                assert brute(s,path)==ref*likelihood
                stats.append((ref/2,likelihood))
            return
        for size in range(limit+1):
            for loc in combinations(queries,size):
                occupied = [*loc,action]+[i for i,_ in path]
                if any(conflicts(i,j) for i,j in combinations(occupied,2)):
                    continue
                for x in product(SIGNS,repeat=size):
                    future = tuple(zip(loc,x))
                    for s in SIGNS:
                        increments = []
                        for y in SIGNS:
                            lhs = M(s,future,path+((action,y),))-M(s,future,path)
                            rhs = sum(M(s,future+((action,z),),path) *
                                      (1+eta*y*z)/2 for z in SIGNS)
                            assert lhs==rhs
                            increments.append(lhs)
                            checks += 1
                        assert sum(increments)==0
        for y in SIGNS:
            visit(path+((action,y),))
    visit(())
    assert sum(p for p,_ in stats)==sum(p*f for p,f in stats)==1
    chi2 = sum(p*(f-1)**2 for p,f in stats)
    # Proof's h=2 version with the exact sup likelihood ratio of this BSC.
    bound = (1+n*(1+eta)**2*max(map(abs,alpha))**2)**limit-1
    assert 0<chi2<=bound
    print('exact increments',checks,'transcripts',len(stats)//2,
          'chi-square',chi2,'bound',float(bound))


    # Compare all hybrid games. For each i allow the entire field of
    # nonconflicting raw variables AND the seam to be seen after i.
    def joint(s,path,noise):
        return sum((1+s*c*F(1,2))/4 *
                   prod((1+noise*y*alpha[j]*c)/2 for j,y in path) for c in SIGNS)

    worst = F(0)
    for i in queries:
        far = [j for j in queries if not conflicts(i,j)]
        tv = F(0)
        for s in SIGNS:
            for z in product(SIGNS,repeat=len(far)):
                tail = tuple(zip(far,z))
                for x in SIGNS:
                    tv += abs(joint(s,((i,x),)+tail,1)-joint(s,tail,1)/2)/2
        worst = max(worst,tv)
    laws = []
    for j in range(limit+1):
        law = [joint(s,path[j:],eta)/2**min(j,len(path))
               for path in paths for s in SIGNS]
        assert sum(law)==1
        laws.append(law)
    def tvdist(a,b):
        return sum(abs(x-y) for x,y in zip(a,b))/2
    steps = [tvdist(a,b) for a,b in zip(laws,laws[1:])]
    assert max(steps)<=worst
    assert tvdist(laws[0],laws[-1])<=sum(steps)
    print('fresh prefix TV steps',steps,'raw bound per step',worst)


def selection():
    # A selector sees a random address R. Only the addressed item contains B.
    # The event hit has probability 1/m for any fixed item, 1 after selection.
    n = 32
    # Given R=r the conditional information in a lookup is exactly
    # one bit if the values for both B's differ, otherwise zero.
    def info(select):
        def answer(r,b):
            return b if select(r)==r else 0
        return sum(F(answer(r,1)!=answer(r,-1),n) for r in range(n))
    for i in range(n):
        assert info(lambda r:i)==F(1,n)
    assert info(lambda r:r)==1
    print('address selection, fixed gain vs selected gain (bits)',F(1,n),1)


def shares():
    # One group unlocks a sign only at the last share. Each share gets
    # independent binary-channel noise of mean eta. Use integer counts
    # (correct weight 4, flipped weight 1) for exact small checks.
    eta = F(3,5)
    for k in range(2,9):
        states = list(product(SIGNS,repeat=k))
        for j in range(k+1):
            # By sign symmetry take the prefix of observed answers all plus.
            w = [prod(4 if v==1 else 1 for v in u[:j]) for u in states]
            posterior = F(sum(prod(u)*p for u,p in zip(states,w)),sum(w))
            assert posterior==(eta**k if j==k else 0)
        pair = sum(prod(u)*prod(v) for u in states for v in states
                   if prod(u)==prod(v))
        assert pair==2**(2*k-1)
    print('last-share and two-group tests passed through k=8')


if __name__=='__main__':
    exact_game()
    selection()
    shares()
