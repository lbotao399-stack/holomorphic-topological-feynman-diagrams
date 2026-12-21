# Fixed eight-loop four-time constant: exact positive series, plus a complete scale-free control

This note gives a fully fixed real four-time subperiod, not only a moving endpoint, and a separate complete graph benchmark. It does not evaluate the remaining twelve Schwinger integrations of the eight-loop graph or determine arithmetic of its fixed subperiod.

**Exact fixed positive series.** Use the actual signed four-time chart of [the four-time sign theorem](physical_four_time_endpoint_genus.md) with the stated exterior times fixed. The negative sign is global; its magnitude is the integral of K H(x)/U(x)^ν on (0,∞)^4 with positive H coefficients, K=1000^16/16 and ν=11/2. Here U is the scaled precision determinant. Let A=U(0), and c_i=A/[x_i]U, all positive rational. Put x_i=c_i u_i/(1-u_i) for 0≤u_i≤1. The compactified Q=U∏(1-u_i)/A is multi-affine Bernstein with coefficients λ_S=[∏_{i∈S}x_i]U ∏_{i∈S}c_i/A. These are principal minors of the Gram matrix of the four normalized update directions, hence 0<λ_S≤1 (Hadamard) with λ_empty=1. Their exact minimum is between 0.003 and 0.0032 in the fixture. Therefore 0<m=min λ_S≤Q≤1 throughout.

The magnitude of the fixed partial period is exactly a positive absolutely convergent series
K A^(-ν) (∏ c_i) ∑_H H_I (∏ c_i^i) ∑_{k≥0} (ν)_k/k! ∫_[0,1]^4 (1-Q)^k ∏ u_i^i (1-u_i)^(ν−i−2) du,
where H_I ranges over the 256 positive coefficients. Every term divided by the common algebraic normalization is rational: (1-Q)^k is a rational polynomial, and each one-dimensional integral is a Beta of an integer and a half-integer whose sum differs by an integer. To avoid cancellation in explicit expansion, use the nonnegative Bernstein representation of 1−Q, whose products and Beta moments retain nonnegative coefficients. This is not a low-cost quadrature claim. The baseline k=0 is about 0.3442337365672851, computed only as an illustrative decimal from the exact Beta expression. A fully rational stopping rule relative to that baseline: bound the tail from k=N+1 by (ν)_(N+1)/(N+1)!·(1−m)^(N+1)/(1−ρ), where ρ=(1−m)(N+ν)/(N+1), whenever ρ<1. This bounds all errors uniformly over the cube, so the fixed period has arbitrary certified rational intervals (with known algebraic scaling) from finite rational operations. It makes no arithmetic inference.

**Independent complete graph control.** On K4−e with edges (01,02,12,13,23), chart b=23, reduced source (1,2,3), all four other chart times (x,b,y,d)>0, the exact edge-cycle numerator before universal Pf factor is −6U²; U=pq+y(p+q), p=x+b, q=d+1. After the universal factor −1/2, the complete signed density is 3U^(-5/2). Integrating y first gives 2(pq)^(-3/2)/(p+q), and grouping x,b gives the Jacobian p. The p integral is ∫₀∞ p^(-1/2)/(p+q) dp=π q^(-1/2); the final q≥1 integral yields 2π. This is a fully scale-free complete chart period and independently matches the already-known parallel-path all-mark formula with midpoint sources 1 and −6. It is not a new eight-loop result.

Short exact replays:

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

from math import prod
Dct={(i,j,k,l):[A,Z,W,ZW][k+2*l][i+2*j] for i,j,k,l in product((0,1),repeat=4)}
u0=Dct[(0,0,0,0)]
scale=[S.Rational(u0,Dct[tuple(int(i==j) for i in range(4))]) for j in range(4)]
Bcoef={k:S.Rational(v,u0)*prod(scale[i] for i,j in enumerate(k) if j) for k,v in Dct.items()}
m=min(Bcoef.values())
assert S.Rational(3,1000)<m<S.Rational(32,10000) and max(Bcoef.values())==1
print('min/max scaled Bernstein',S.N(m),max(Bcoef.values()),'spread bound',S.N(m**(-S.Rational(11,2))))
nu=S.Rational(11,2)
def beta(i):return S.factorial(i)/S.prod(nu-k for k in range(1,i+2))
lo=S.Rational(1000**16,16)*u0**(-nu)*prod(scale)*sum(h*prod(scale[j]**i*beta(i) for j,i in enumerate(k)) for k,h in H.items())
print('positive absolute baseline',S.N(lo,16))

```

```python
import sympy as S
from itertools import combinations
from htk.graph import Graph
x,y,b,d=S.symbols('x y b d',positive=True)
E=[(0,1),(0,2),(1,2),(1,3),(2,3)];g=Graph(4,E);B=S.Matrix(g.incidence());C=S.Matrix(g.cycle_matrix());t=[x,b,y,d,1]
M=C*S.diag(*t)*C.T; U=S.expand(M.det());K=C.T*M.adjugate()*C
W=S.diag(*[1/S.sympify(i) for i in t])*B;Y=(W*(B.T*W).inv()*S.Matrix([1,2,3])).applyfunc(lambda u:S.cancel(u*U))
N=0
for I in combinations(range(4),2):
 J=[i for i in range(4) if i not in I]
 N+=(-1)**sum(i>j for i in I for j in J)*C[:,I].det()*C[:,J].det()*K[I[0],I[1]]*Y[J[0]]*Y[J[1]]
assert S.expand(N+6*U**2)==0
print('U',U,'N',S.factor(N))

```

Both exact scripts were independently rerun. The full K4-minus-edge result is a control, already covered by the parallel-path family.
