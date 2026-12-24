# Uniform rigorous cutoff for positive phase on the bridge rectangle

Scope: eta in [204/1000,232/1000] and delta in [34/10000,1/50], z=1-delta, k=(1-eta delta)/2; physical normalization is positive. This needs no negative fold continuation. Let F(w)=w H(w), so F'(w)=Phi(w)= integral of exp(wx) Sum_j U_j(x) w^j against normalized arcsine density times (1-qx)^(-3/2). At w>0 put u=1/(w delta). Exact source factorization gives P=-delta^(-3) Sum_j U_j(x)(delta u)^(3-j), polynomial. At u<=1/3, eight exact Bernstein x boxes covering [0,1] give P>=0. Strict at x=0 for finite w, because U0(0)=-8 delta^2 eta(1+delta eta)^2 and U1,2,3 vanish there; continuity gives interior strict mass. Thus F'<0 for w>=3/delta.

Upper bound F(3/delta)<=192 C_U delta^(-5/2) exp(3/delta): 1-q=delta gamma>=delta/2, all U terms divisible by delta^2 and their shifted absolute sum, using outer endpoints, bounds Sum_j|U_j| by C_U delta^2. Thus |Phi(w)|<=3 C_U sqrt(delta)(1+w)^3 exp(w), and 1+3/delta<=4/delta. On w in [4/delta,5/delta] and x in [.99,1], Bernstein gives positive P>=p_min. Since delta^3 w^3>=64 and arcsine mass of this x range exceeds 1/20, negative integral from this subset alone exceeds (16/5)p_min delta^(-1) exp(3.96/delta). The rest after 3/delta cannot increase F. The ratio is >= p_min delta^(3/2) exp(.96/delta)/(60 C_U). The delta-dependent factor is decreasing up to delta=.02, and there exceeds .0028*2^67 (compare exp(5/7)>2 by first five terms). Exact ratio lower >57182. Thus H(5/delta)<0, and no positive root has w>=5/delta. There is at most one root on [3/delta,infinity); it is simple if it exists. This is not a census of 0<w<3/delta.

Author cold-style exact replay exit 0: delta factor power 3; derivative cone PASS; p_min~2.89601809752845e-9; C_U~348.78270411954645; comparison lower ~57182.45823984752, H(5/delta)<0 PASS. Immutable source input SHA is checked in code. Use python checker.py scaled_u.json, preserving default assertions.

```python
from pathlib import Path
import sys,json,hashlib,sympy as Y
from fractions import Fraction as F
from itertools import product
from math import comb
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
d,e,x,u=Y.symbols('d e x u')
zz=Y.Poly(1-d,d,e,x,u);kk=Y.Poly((1-d*e)/2,d,e,x,u);xx=Y.Poly(x,d,e,x,u);du=Y.Poly(d*u,d,e,x,u)
A=[]
for j,L in enumerate(U):
 A.append(sum(Y.Rational(n,b)*xx**i*zz**p*kk**q for ((i,p,q),n,b) in L))
PP=-sum(A[j]*du**(3-j) for j in range(4))
m=min(i for (i,j,k,l),c in PP.terms());print('delta factor power',m)
Q0={(i-m,j,k,l):F(c) for (i,j,k,l),c in PP.terms()}
def bern_at(P,dom):
 # Evaluate one coordinate-affine transform and its monomial-to-Bernstein change in one pass.
 for D,(a,b) in enumerate(dom):
  deg=max(q[D] for q in P)
  ker=[[sum(F(comb(k,j)*comb(i,j),comb(deg,j))*a**(k-j)*(b-a)**j for j in range(min(i,k)+1)) for k in range(deg+1)] for i in range(deg+1)]
  Q={}
  for t,c in P.items():
   for i in range(deg+1):
    k=t[:D]+(i,)+t[D+1:]
    Q[k]=Q.get(k,F(0))+ker[i][t[D]]*c
  P=Q
 return P
domain=[(F('.0034'),F('.02')),(F('.204'),F('.232'))]
X=[F(0),F(1,4),F(1,2),F(3,4),F(7,8),F(15,16),F(31,32),F(63,64),F(1)]

# Global right derivative cone at w*d >=3.
for i in range(len(X)-1):
 E=bern_at(Q0,domain+[(X[i],X[i+1]),(0,F(1,3))])
 assert min(E.values())>=0
print('PASS exact right derivative cone w*d>=3')
V=bern_at(Q0,domain+[(F('.99'),1),(F(1,5),F(1,4))])
pmin=min(V.values());print('pointwise strong negative margin normalized',float(pmin));assert pmin>0
C_U=sum(abs(F(c))*F('.02')**(i-2)*F('.232')**j for Uj in A for ((i,j,k,l),c) in Uj.terms())
assert all(i>=2 for Uj in A for ((i,j,k,l),c) in Uj.terms())
print('shifted source norm constant',float(C_U))
assert sum(F(5,7)**j/F(__import__('math').factorial(j)) for j in range(5))>2
# At d=.02, d^(3/2)>.0028 and exp(.96/d)=exp(48)>2^67.
rat=pmin*F('.0028')*2**67/(60*C_U)
print('negative/positive comparison lower',float(rat))
assert rat>1
print('PASS H(5/d)<0 uniformly')
```

Independent pinned-input replay exited successfully, including the exact derivative cone, strict negative phase cutoff and mass comparison. This is a positive-tail result, not an identification of the negative branch.
