"""Exact test of the central holomorphic multitheta Gaussian coefficient."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import prod

count = 0
for m in (2, 4, 6):
    v = F(3, 7)
    alpha = [F(1)] + [F(2*i+1, 2*m+3) for i in range(1,m+1)]
    side = [F(0)] + [F(3+i, 5+2*i) for i in range(1,m+1)]
    C = [[v*alpha[i]*alpha[j] + (side[i] if i==j else 0)
          for j in range(m+1)] for i in range(m+1)]
    @lru_cache(None)
    def real_wick(x):
        if not x: return F(1)
        if len(x)%2: return F(0)
        return sum(C[x[0]][x[j]]*real_wick(tuple(sorted(x[1:j]+x[j+1:])))
                   for j in range(1,len(x)))
    for jet in range(m+1):
        z = tuple(range(1,m+1))+(jet,)
        perms = set(permutations(z))
        multiplicity = 1 if jet==0 else 2
        out = F(0)
        for modes in product((0,1), repeat=m):
            ur = tuple(sorted(i if mode==0 else 0 for i,mode in enumerate(modes,1)))
            zb = [0]+[0 if mode==0 else i for i,mode in enumerate(modes,1)]
            moment = multiplicity*sum(prod(2*C[k][j] for k,j in zip(zb,p))
                                      for p in perms)
            out += (-1)**sum(modes)*moment*real_wick(ur)
        expected=prod(range(1,m,2))*v**(m//2)*(2*v)*prod(2*s for s in side[1:])
        if jet: expected*=2*alpha[jet]
        assert out==expected,(m,jet,out,expected)
        count+=1
    # Half-integer Gamma ratio; the sqrt(pi) factors cancel.
    k=m//2
    ratio=1/prod(F(5+2*j,2) for j in range(k))
    assert F(2)**(1-k)*prod(range(1,m,2))*ratio==F(6,(m+1)*(m+3))
print(count,"exact unconditioned Wick pairings and three Gamma normalizations passed.")
