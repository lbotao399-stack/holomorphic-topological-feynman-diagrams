# Exact three-time physical fibre: a rational conic and a strictly signed eight-loop example

This extends [the two-time reduction](physical_two_time_elementary_fibre.md) by one variable. Keep all other times fixed positive. Assume three free chart edges x,y,z have independent cycle columns and that deleting all three from the precision leaves M0 positive definite. Then the actual finite marked H=T=1 signed fibre over (0,∞)³ is a finite combination of elementary functions and classical dilogarithms at algebraic letters when the fixed data are algebraic. This is a constructive reduction; no final dilogarithm sum or remaining exterior integration is claimed.

Write U=a(z)+b(z)x+c(z)y+d(z)xy. The four coefficients are affine and positive for z≥0. Rank-two update in x,y at fixed z gives bc−ad=L² where L is the mixed cycle-column pairing through adj(M0+z wwᵀ), affine in z. With arbitrary allowed finite mark, the common denominator exponent is ν=3/2+3n/2+m and each numerator coordinate degree is ≤ν−3/2, as in the pair reduction. Because all eight coefficients of U are positive (determinant lemma with the three independent columns), U≥κ(1+x)(1+y)(1+z) and every numerator monomial converges absolutely over the triple fibre.

For one numerator monomial integrate y by Beta. In the x integration let r=√(a+bx). The integrand is an even rational function of r with only the 0 and d r²+L² pole factors, since the half-integral power becomes integral after the Jacobian dx=2r dr. It decays at infinity, so polynomial parts are absent. At L≠0, ordinary partial fractions in r² and the elementary recurrence for powers of d r²+L² give a rational endpoint term in (z,√a) and a term consisting of a rational function in (z,√d) times arctan(L/√(ad)) with the signed real branch. The latter comes from evaluating the simple quadratic pole from r=√a to infinity; all higher powers reduce to it and rational terms. If L is identically zero there is no arctangent; isolated zeros are removable in the original pair integral, and one may split the z range there to take common limits instead of integrating singular partial fractions separately.

Only the radicals √a and √d are needed jointly. Their squares are affine, so the field lies on the conic d₁(√a)²−a₁(√d)²=d₁a₀−a₁d₀ over the algebraic coefficient field. An algebraic point is given by z=0, and line-through-point parametrization is rational; proportional/constant affine functions reduce to a single radical directly. The physical real curve follows the positive square roots from z=0, and can be subdivided at poles of the parameterization. Under this substitution dz and all coefficients become rational and arctan becomes a log of a rational function (work with the continuous real branches or use complex logs in matching pairs). The last primitive consists of rational/log/dilog terms by factoring rational coefficients over the algebraic closure and integration by parts of higher poles. Possible artificial poles and end limits are taken in the original convergent sum. Thus there is no forced positive genus in this ordering at three variables; the statement does not exclude other representations or arithmetic cancellations.

**First-growth signed triple fixture.** Use the same n=8 graph, cut, source, edge orientation, and fixed times as [the previous signed fibre](physical_first_growth_n8_signed_two_time_fibre.md), now freeing also z=t23. The three times are S chord directions, so independence and deletion positivity follow. Use scaled precision Mtilde=1000 M and Utilde=det Mtilde. Its (a,b,c,d,L) affine coefficient tuple has intercept
(7085286357176029001, 2040174281183044002000, 4062276462318084006000, 1027156331293100008000000, 1005015035051025002000)
and slope
(4054227399300084007000, 1023128287278102010000000, 1019104225203066006000000, 6051148175076008000000000, 1009030044033017002000000).
Thus L>0 for all z≥0 and no real split is needed in this fixture. The signed physical chart integrand remains −1000^16 H/(16 Utilde^(11/2)); H=Haf(C_Sᵀ adj(Mtilde) C_S) has exactly 64 positive integer coefficients on {0,1,2,3}³, no other monomials. The full signed triple fibre is strictly negative, absolutely convergent, and covered by the exact dilog procedure above. Nothing is asserted about the other 13 integrations.

Exact fast replay (integer/rational arithmetic, 1.5s in the pinned checkout): each adjugate compression is triaffine and recovered from the 8 cube corners. The signs of all 64 coefficients and the affine denominator data are output without floating-point calculations.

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
A3=[E.index((0,8)),E.index((1,2)),E.index((2,3))]
Mbits={}
for bits in product([0,1],repeat=3):
 O=tuple(sorted(e for e,b in zip(A3,bits) if not b))
 Mbits[bits]=N(O)
F={}
for bits in Mbits:
 F[bits]=sum(((-1)**sum(b-k for b,k in zip(bits,K))*v for K,v in Mbits.items() if all(k<=b for k,b in zip(K,bits))),S.zeros(8))
@lru_cache(None)
def h(R):
 if not R:return {(0,0,0):1}
 j,*Q=R;out={}
 for l,k in enumerate(Q):
  z=times({b:m[j,k] for b,m in F.items() if m[j,k]},h(tuple(Q[:l]+Q[l+1:])))
  for b,v in z.items():out[b]=out.get(b,0)+v
 return {k:v for k,v in out.items() if v}
H=h(tuple(range(8)))

def val(k):
 mz=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(k-1)*D*C[:,A3[2]]*C[:,A3[2]].T
 wx=D*C[:,A3[0]]*C[:,A3[0]].T;wy=D*C[:,A3[1]]*C[:,A3[1]].T
 a=mz.det();b=(mz+wx).det()-a;c=(mz+wy).det()-a
 d=(mz+wx+wy).det()-a-b-c
 ell=D*a*(C[:,A3[0]].T*mz.inv()*C[:,A3[1]])[0]
 assert b*c-a*d==ell**2
 return a,b,c,d,ell
A=val(0);D1=tuple(y-x for x,y in zip(A,val(1)))
print('Hsigns',len(H),sum(1 for v in H.values() if v>0),sum(1 for v in H.values() if v<0))
print('abcdL at 0',A,'slopes',D1)

```

Independent replay: all 64 polynomial coefficients were positive, and all ten affine coefficients above matched exactly. Use `PYTHONPATH=code` from the repository root.
