import sympy as S
from itertools import product
from fractions import Fraction as F

z,R,T=S.symbols("z R T",positive=True)
assert S.simplify(S.sqrt(R)*z/S.sqrt(R*T)-z/S.sqrt(T))==0

# Symmetric ear split leaves min/max of the nine time ratios fixed.
for b,c,X,Y,Z in ([F(2),F(3),F(5),F(7),F(11)],[F(2,7),F(1,5),F(3,4),F(10,3),F(11,7)]):
    ss=[F(1,3),F(2,7),F(5,6)]
    def times(ss):
        return [b,c,F(1)]+[tot*s for tot,s0 in zip((X,Y,Z),ss) for s in (s0,1-s0)]
    base=times(ss)
    for flip in product((0,1),repeat=3):
        tt=times([1-s if f else s for f,s in zip(flip,ss)])
        assert (min(tt),max(tt))==(min(base),max(base))

# Exact mixed Wick moments used for the positive Gaussian densities.
U,W,H,s,t=S.symbols("U W H s t")
mg=S.exp((U*s*s+W*t*t+2*H*s*t)/2)
def moment(i,j):
    return S.diff(mg,s,i,t,j).subs({s:0,t:0})
assert moment(2,2)==2*H**2+U*W
assert moment(4,2)==12*H**2*U+3*U**2*W
assert moment(3,1)==3*H*U
assert moment(5,1)==15*H*U**2
assert moment(3,3)==6*H**3+9*H*U*W

# Finite projective Beta moments after all P or Q shifts used in the proof.
alpha=F(1,4)
for i,j in ((1,2),(1,1),(0,2),(0,1),(1,0)):
    for mode,beta in (("P",alpha),("Q",alpha),("P",-alpha)):
        first=2+j+(beta if mode=="Q" else 0)
        second_start=i+j+beta
        second_end=2-i-(beta if mode=="P" else 0)
        assert 0<first<F(9,2) and second_start>0 and second_end>0
assert 0<alpha<1
print("Exact finite-ray scale, symmetric split domain, positive Gaussian Wick moments, and projective Beta margins passed.")
