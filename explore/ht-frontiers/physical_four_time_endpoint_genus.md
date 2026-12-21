# Four Schwinger times: endpoint radical genus and an actual signed n=8 fixture

This analyzes the integration order x,y,z,w obtained from [the three-time conic reduction](physical_three_time_conic_schwinger_fibre.md). It does not establish the minimal function class of the final four-time fibre.

After integrating x,y while keeping z,w, the exact pair reduction introduces the radicals sqrt(a(z,w)),sqrt(d(z,w)), with a,d bilinear in z,w and affine in z at fixed w. Thus the z conic depends on w. Write a=a0(w)+a1(w)z and d=d0(w)+d1(w)z. The endpoint directions sqrt(a/d) at z=0 and z=∞ are respectively sqrt(a0/d0) and sqrt(a1/d1). Suppose the four affine polynomials a0,a1,d0,d1 have nonzero slopes and distinct finite zeros. Each ratio square class has exactly its own pair of distinct simple finite places, with no odd valuation at infinity. The ratio-field extension over C(w) has degree four, branches at the four finite roots with ramification index two, and nowhere else. Riemann–Hurwitz gives 2g−2=−8+4·2=0, or g=1. Hence no single rational parameter can simultaneously rationalize these two ordered endpoint ratios. If instead one retains all four individual roots, the field has degree 16 with four simple finite branch places and one at infinity (the common sign flip); its genus is 5 from 2g−2=−32+5·8. The product ratio yields the quadratic subfield with radical sqrt(a0 a1 d0 d1), itself a genus-one curve; it does not replace the degree-four simultaneous ratio field.

This is a precise representation obstruction, not proof these endpoint ratios survive summation, nor proof the physical period is elliptic. Alternative orders, identities or field projections can eliminate them. At a special exactly factorized four-column configuration, the fourth integration can be simpler: if w's column is orthogonal to the other three in the M0⁻¹ pairing (positive-definite deletion M0), then U=(1+κw)U_3, κ>0. The entire cleared physical numerator is polynomial so each w monomial integrates by an independent one-variable Beta, leaving the three-time dilog theorem. Parallel fourth and first columns also allow merging weighted times by a simplex substitution when the resulting merged monomials are separately integrable, but are not needed for the strict fixture.

**Actual n=8 signed four-time fibre.** Free x=t08,y=t12,z=t23,w=t56 in the first-growth fixture, preserving the other fixed times, cut and source. The four columns are independent (internal S chord basis) and deleting them leaves a positive-definite precision because the crossing columns span. With scaling D=1000 the actual signed integrand is −D^16 H/(16 Utilde^(11/2)). Exact integer interpolation at 16 cube corners and the hafnian recurrence give exactly 256 strictly positive coefficients on {0,1,2,3}⁴ (no other monomials). Thus integration over all four times is absolutely convergent and strictly negative; this requires no approximation. An exact one-dimensional w integral of the three-time log/dilog expressions remains, with proper common endpoint limits. The four affine pairs (intercept,slope) in order a0,a1,d0,d1 are:
(6065168127026001,7079221189049003000),
(4048159186067007000,4050179240114017000000),
(2033136185084008000000,1025123195108016000000000),
(1017075115060008000000000,5034073060016000000000000).
Their roots are exactly distinct. The mixed determinant square root L(z,w), in terms (1,z,w,zw), has coefficients
(−2997979980998000,−2002993988998000000,1005018033031006000000,1009032047027006000000000).
Its apparent zero curves are handled by the same common-limit rule of the three-time theorem, not extra physical singularities on the positive domain. No full twelve-exterior-time integration or final arithmetic inference is claimed.

**Exact replay:** pinned graph incidence/cycle construction; SymPy integer/rational arithmetic, about 1.2s. Checks all 256 coefficients and all four distinct affine roots.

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

```

Independent replay confirmed all 256 positive coefficients and the distinct endpoint roots exactly. Use `PYTHONPATH=code` from the checkout root.
