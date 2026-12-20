from itertools import combinations
from fractions import Fraction as F
import random
import sympy as S
G=S.Matrix([[-1,0,0,0,0],[0,0,-1,0,0],[-1,0,1,0,0],[0,0,0,-1,0],[-1,0,0,1,0],[0,-1,0,0,0],[1,-1,0,0,0],[0,0,0,0,-1],[0,-1,0,0,1]])
C=S.Matrix([[-1,1,1,0,0,0,0,0,0],[-1,0,0,1,1,0,0,0,0],[0,0,0,0,0,-1,0,1,1],[1,0,0,0,0,-1,1,0,0]])
assert C*G==S.zeros(4,5)
max_ch=[]
for n in range(1,9):
    max_ch.append(max(n-G[list(I),:].rank() for I in combinations(range(9),n)))
assert max_ch==[0,0,1,1,2,2,3,3]
assert min(i+1-2*c for i,c in enumerate(max_ch))==1
def greedy(mat,order):
    out=[]
    for i in order:
        if mat[out+[i],:].rank()>len(out):
            out.append(i)
    return set(out)
rng=random.Random(197)
for test in range(12):
    order=rng.sample(range(9),9)
    # Flips on an arbitrary nonempty subset of variable heads.
    Fg=G.copy()
    for row in range(9):
        for col in range(5):
            if Fg[row,col]==-1 and rng.randrange(2):
                Fg[row,col]=1
    low=greedy(Fg,order)
    high=greedy(C.T,reversed(order))
    assert len(low)==5 and len(high)==4
    for k in range(1,9):
        pref=set(order[:k])
        cr=k-Fg[list(pref),:].rank()
        ch=k-G[list(pref),:].rank()
        assert cr<=ch
        assert len(low&pref)==k-cr
        assert len(high&pref)==ch
    # Every nonzero pair of complementary upper minors has all prefix powers at least one.
    top=order[-1]; others=set(order[:-1])
    for It in combinations(order[:-1],4):
        I=set(It); J=others-I
        if C[:,list(J)].det()==0 or Fg[list(set(range(9))-I),:].det()==0:
            continue
        for k in range(1,9):
            pref=set(order[:k]); cr=k-Fg[list(pref),:].rank(); ch=k-G[list(pref),:].rank()
            assert (len(I&pref)-cr)+2*(len(J&pref)-ch)>=1
# Optimize derivative/removed-shape cost with E-1=8, and consistency of separated signed fractions.
assert F(1)-8*F(1,9)==F(1,9)
assert -F(1,9)-3*F(1,3)-F(2,3)==-F(16,9)
print("Exact proper-prefix ranks, signed greedy basis exponents, upper-rate powers and zero-mode arithmetic passed.")
