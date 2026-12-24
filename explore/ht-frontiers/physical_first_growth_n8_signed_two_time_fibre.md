# Actual eight-loop growth graph: strictly signed exact two-time fibre

This is a two-variable Schwinger integral in the first growth graph (not a full sixteen-variable period). It uses the physical rank-one single exterior term, with no current mark needed on the fibre.

First growth: replace 01 in the six-loop seed by 0−8−9−1 and attach 8−5 and 9−4. Keep original cut side A={0,1,2,3,8,9}, chart b=34; enumerate edges lexicographically except b last. Let S be all eight internal edges, T the crossing spanning tree. Put t_b=1, t_e=1/1000 on T-b and t_e=1 on S except x=t08 and y=t12. Choose vertex potentials with jump 1/1000 at A, so the reduced source (ground 9) is (2,2,1,1001/1000,−2001/1000,−3,−2,−1,1), independent of x,y. Then all S currents vanish and the product of T-b currents is +1. The unique surviving exterior term is S top, T-b holomorphic, and its fixed orientation sign is −1 in the replay convention.

Let D=1000, Mtilde=D M, Utilde=det Mtilde, and H(x,y)=Haf(C_Sᵀ adj(Mtilde) C_S). The exact polynomial from the replay is
Utilde=7078304506369108008000000 xy + 1025168461559285054002000 x + 1023166501665384090006000 y + 4061312685657260036001.
All 16 coefficients of H with exponent pairs in {0,1,2,3}² are positive, verified by exact integer four-corner adjugate interpolation and the recursive pairing sum below; no others are nonzero. Since U=Utilde/D^8 and covariance is D adj(Mtilde)/Utilde, the signed physical normalized chart integrand is −D^16 H/(16 Utilde^(11/2)), with universal (-1/2)^4 included. Thus the whole positive two-time fibre has strict negative sign and is nonzero. Its exact elementary representation is −D^16/16 times the sum over the 16 H coefficients multiplying their two Beta-hypergeometric kernels of [the elementary two-time formula](physical_two_time_elementary_fibre.md), with ν=11/2 and parameters from Utilde. The largest monomial degrees are strictly below ν−1, so the signed integral also converges absolutely. No integration over the remaining 14 chart times is inferred here.

Exact replay. SymPy uses rational/integer arithmetic; all determinants and the 16 sign checks are exact. The loop can be retained as a search or restricted to the selected edge pair. To print full monomial coefficients replace the final print by print(H).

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
def times(P,Q):
 out={}
 for (a,b),p in P.items():
  for (c,d),q in Q.items():out[a+c,b+d]=out.get((a+c,b+d),0)+p*q
 return out
for e,f in combinations(I,2):
 a=N((e,f));a10=N((f,))-a;a01=N((e,))-a;a11=N(())-a-a10-a01
 def h(R):
  if not R:return {(0,0):1}
  j,*Q=R;out={}
  for l,k in enumerate(Q):
   z=times({(0,0):a[j,k],(1,0):a10[j,k],(0,1):a01[j,k],(1,1):a11[j,k]},h(Q[:l]+Q[l+1:]))
   for b,v in z.items():out[b]=out.get(b,0)+v
  return out
 H={k:v for k,v in h(list(range(8))).items() if v}
 signs={S.sign(v) for v in H.values()}
 if len(signs)==1:
  from functools import reduce
  fac=reduce(S.gcd,H.values())
  x,y=S.symbols('x y')
  M=M0+D*(x-1)*C[:,e]*C[:,e].T+D*(y-1)*C[:,f]*C[:,f].T
  hu=S.expand(M.det())
  R=J[:-1]
  phi=S.Matrix([S.Rational(int(i in A)-int(9 in A),D) for i in range(9)])
  tt=[S.Rational(1,D) if j in R else S.Integer(1) for j in range(17)]
  Y=S.diag(*[1/v for v in tt])*B*phi
  sg=(-1)**sum(i>j for i in I for j in R)*C[:,I].det()*C[:,R].det()
  print('found',E[e],E[f], 'Hfactor',fac,'U',hu, 'sg',sg,'prodY',S.prod(Y[j] for j in R),'lambda',list(B.T*Y),'ncoeff',len(H),'min',min(H.values()))
  break
else: print('no')

```

The root cold replay returned orientation `-1`, holomorphic current product `1`, the stated source and denominator, exactly 16 coefficients, and a strictly positive minimum integer coefficient. Run with `PYTHONPATH=code` from a repository checkout.
