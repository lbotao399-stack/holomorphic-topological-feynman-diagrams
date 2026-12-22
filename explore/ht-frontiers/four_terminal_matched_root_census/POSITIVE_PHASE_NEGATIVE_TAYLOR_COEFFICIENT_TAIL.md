# Exact negative Taylor coefficient tail for positive phase

Same bridge rectangle eta in [.204,.232], delta in [.0034,.02]. Use physical-angular H with positive normalization and F(w)=w H(w). Then F'(w)=sum_{n>=0} c_n w^n/n!, and H(w)=sum_{n>=0} c_n w^n/(n+1)!, where
c_n=integral x^n Sum_{j=0}^3 (n)_{fall j} U_j(x)/x^j against dmu_q=dx/[pi sqrt(x(1−x))(1−q x)^(3/2)].
All U_j divisible by x^j in the pinned input. For n delta>=3 put u=1/(n delta). Then −delta^(-3)(delta u)^3 times the polynomial in the integrand is the polynomial
P=−delta^(-3) Sum_j (U_j/x^j)(delta u)^(3−j) Product_{h=0}^{j−1}(1−h delta u).
It is nonnegative over all x∈[0,1] and u∈[0,1/3] by the eight exact x-slab Bernstein checks below. At x=0 only U0 and U1/x survive, respectively c<0 and 2c, so strict negative integrand in some x>0 neighborhood. Therefore c_n<0 whenever n delta>=3, in particular n>=883 across the rectangle. This is a finite-prefix reduction, not yet a claim of at most one positive root; a rigorous sign-variation check remains for n<3/delta. An exact path to compress the prefix uses I_n=integral x^n dmu_q and the identity q(n+1/2) I_{n+2}−(n+1+nq) I_{n+1}+(n+1/2) I_n=0 (endpoint-zero integration by parts of x^(n+1/2)(1−x)^(1/2)(1−q x)^(-1/2)). Finite sign variations would then bound positive real zeros counted with multiplicity, by the analytic power-series extension of Descartes rule or a direct one-switch monotonic factor proof.

Independent cold replay EXIT0, delta factor 3 and eight exact Bernstein cones nonnegative. `python checker.py scaled_u.json`.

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
from math import prod
Ap=[Y.Poly(Y.cancel(V.as_expr()/x**j),d,e,x,u) for j,V in enumerate(A)]
PP=-sum(Ap[j]*du**(3-j)*prod((1-h*du) for h in range(j)) for j in range(4))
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
print('PASS exact Taylor coefficient sign cone n*d>=3')
```
