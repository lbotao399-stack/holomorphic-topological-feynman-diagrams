# Nonzero arctangent discontinuity of actual eight-loop two-time fibre

This concerns the actual signed n=8 growth example with four free times x,y,z,w from [the four-time fibre fixture](physical_four_time_endpoint_genus.md). Let G(z,w) be its signed integral over x,y only. The result detects a surviving logarithmic channel in this partially integrated function and describes its separated continuation. It is not a theorem that the final four-time period is elliptic or elementary.

Keep the scaled Utilde=a+bx+cy+dxy, with a,b,c,d,L bilinear in z,w and ad+L²=bc. The signed numerator polynomial in x,y, H=Σ H_ij(z,w) x^i y^j, is the actual single-term hafnian numerator; each H_ij has degree ≤3 in each remaining variable. Suppress the global nonzero real factor −1000^16/16. After y integration the physical x one-form is
Σ H_ij B(j+1,ν−j−1) x^i (a+bx)^(j+1−ν)/(c+dx)^(j+1) dx,
with ν=11/2. At x0=−c/d let Q0=a+b x0=−L²/d. On one local sheet its rationalized finite pole has residue Q0^(1−ν) times the rational expression
Σ H_ij B(j+1,ν−j−1)d^(−j−1) Σ_{k=0}^{min(i,j)}
binom(i,k) x0^(i−k) binom(j+1−ν,j−k) b^(j−k) Q0^k.
This is direct Taylor coefficient extraction, and the Beta value is rational j!/∏_{k=1}^{j+1}(ν−k). It detects exactly the arctangent coefficient (up to a nonzero branch-independent convention factor), because the only nonrational definite x primitive comes from the simple partial fraction residue at the quadratic roots after square-root rationalization. At z=w=1, the exact normalized rational expression is 26440 mod 1000003, with all divided quantities units. Thus the signed numerator does not cancel that channel. The exact replay also verifies b,c define distinct irreducible bilinear divisors, each different from a,d,L.

At a generic point on either divisor b=0 or c=0, a,d,L are nonzero and ad+L²=0. In G the genuine arctangent term has argument L/√(ad) hitting either i or -i, giving a logarithmic continuation there. The other x primitive terms are meromorphic on the local square-root sheet and cannot cancel this log. The separated jump of G around either divisor is a nonzero constant multiple of the residue above. Its coefficient lies in the single-root conic field C(z,w,√d), with no √a: Q0^(1−ν)=(-L²/d)^(-9/2) is rational(z,w) times √d (equivalently rational/√d). This is a precise separated first-cut/log channel in the actual physical signed function, not just possible radicals in a denominator.

For every real w≥1/1000 the affine L(z,w) is strictly positive for z≥0, as are a,b,c,d. In this range the separated jump coefficient is nonsingular on the real z ray and is O(z^(-5/2)) at infinity: H_ij has degree at most 3, b,d,Q0 each scale linearly with z, x0 is bounded, the inner binomial sum is O(z^j), and Q0^(−9/2) supplies the final decay. Therefore its whole z integral is an exact rational/log integration after r=√d, with r from √d(0,w) to infinity. This describes the function class after this specific separated discontinuity: there is no genus-one z curve in this channel. It does not justify exchanging this separated jump with the monodromy operation of the fully z-integrated family, which can involve moving contours; nor does it bound the genus of the subsequent w integration or the untouched part of G.

Exact replay (pinned checkout, approximately 1.8 s). It computes the entire signed hafnian numerator and checks the residue by rational modular evaluation.

```python
from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000
M0=C*S.diag(*[D if e in I or e==16 else 1 for e in range(17)])*C.T
Ci=C[:,I]
@lru_cache(None)
def N(O):
 M=M0-sum((D*C[:,e]*C[:,e].T for e in O),S.zeros(8))
 # integer-scaled cycle precision
 return Ci.T*(M.inv()*M.det())*Ci

from itertools import product
def times(P,Q):
 out={}
 for a,p in P.items():
  for b,q in Q.items():
   k=tuple(x+y for x,y in zip(a,b));out[k]=out.get(k,0)+p*q
 return out
A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
Mbits={}
for bits in product([0,1],repeat=4):
 O=tuple(sorted(e for e,b in zip(A3,bits) if not b))
 Mbits[bits]=N(O)
F={}
for bits in Mbits:
 F[bits]=sum(((-1)**sum(b-k for b,k in zip(bits,K))*v for K,v in Mbits.items() if all(k<=b for k,b in zip(K,bits))),S.zeros(8))
@lru_cache(None)
def h(R):
 if not R:return {(0,0,0,0):1}
 j,*Q=R;out={}
 for l,k in enumerate(Q):
  z=times({b:m[j,k] for b,m in F.items() if m[j,k]},h(tuple(Q[:l]+Q[l+1:])))
  for b,v in z.items():out[b]=out.get(b,0)+v
 return {k:v for k,v in out.items() if v}
H=h(tuple(range(8)))

def val(k,l):
 mz=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(k-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(l-1)*D*C[:,A3[3]]*C[:,A3[3]].T
 wx=D*C[:,A3[0]]*C[:,A3[0]].T;wy=D*C[:,A3[1]]*C[:,A3[1]].T
 a=mz.det();b=(mz+wx).det()-a;c=(mz+wy).det()-a
 d=(mz+wx+wy).det()-a-b-c
 ell=D*a*(C[:,A3[0]].T*mz.inv()*C[:,A3[1]])[0]
 assert b*c-a*d==ell**2
 return a,b,c,d,ell

A=val(0,0);Z=tuple(y-x for x,y in zip(A,val(1,0)));W=tuple(y-x for x,y in zip(A,val(0,1)));ZW=tuple(y-x-i-j for x,i,j,y in zip(A,Z,W,val(1,1)))
print('Hsigns',len(H),sum(1 for v in H.values() if v>0),sum(1 for v in H.values() if v<0))
forms=[(A[0],W[0]),(Z[0],ZW[0]),(A[3],W[3]),(Z[3],ZW[3])]
assert len({-S.Rational(a,b) for a,b in forms})==4
print('a0,a1,d0,d1 as (intercept,slope)',forms)
print('L terms',A[4],Z[4],W[4],ZW[4])

from math import comb
P=1000003
def rat(v):
 q=S.Rational(v);return int(q.p)*pow(int(q.q),-1,P)%P
a,b,c,d,ell=[sum(v) for v in zip(A,Z,W,ZW)]
X=-S.Rational(c,d);Q=a+b*X
assert Q== -S.Rational(ell**2,d) and Q!=0
nu=S.Rational(11,2)
J={}
for (i,j,k,l),v in H.items():J[i,j]=J.get((i,j),0)+v
res=0
for (i,j),v in J.items():
 beta=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 delta=sum(comb(i,k)*X**(i-k)*S.binomial(j+1-nu,j-k)*b**(j-k)*Q**k for k in range(min(i,j)+1))
 res=(res+rat(v)*rat(beta)*pow(int(d)%P,-j-1,P)*rat(delta))%P
print('a,b,c,d,L at z=w=1',a,b,c,d,ell)
print('Q-residue normalized',res)
assert res

print('four forms', [tuple(K[i] for K in (A,Z,W,ZW)) for i in range(5)])
for i in (1,2):
 f=[K[i] for K in (A,Z,W,ZW)]
 assert f[0]*f[3]!=f[1]*f[2]
 assert all(S.Matrix([[K[i] for K in (A,Z,W,ZW)],[K[j] for K in (A,Z,W,ZW)]]).rank()==2 for j in range(5) if j!=i)

```

Run the exact replay with `PYTHONPATH=code` from the checkout root. An independent run reproduced residue `26440` modulo `1000003` and the stated irreducible bilinear divisors.
