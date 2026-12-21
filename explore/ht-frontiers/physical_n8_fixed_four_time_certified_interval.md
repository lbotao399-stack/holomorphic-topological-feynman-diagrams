# Certified adaptive interval for the fixed signed eight-loop four-time fibre

For the actual eight-loop first-growth chart, fixed exterior times and source in [the pinned signed four-time fixture](physical_four_time_endpoint_genus.md), the signed four-time integral lies in
[-9761656561/2500000000, -8714320559/2500000000]
(approximately [-3.9046626244,-3.4857282236]) in its specified physical normalization. This integrates exactly the four free times t08,t12,t23,t56 over their full positive domains. The other twelve chart times are still fixed; this is not the full graph period.

Use the positive magnitude and compactification of [the positive compactification](physical_n8_fixed_four_time_positive_series.md). Let Hc be the positive Bernstein numerator in u, Q the positive multiaffine scaled determinant (normalized relative to its all-zero coefficient U0), and density dμ=Hc∏(1-u_i)^(1/2) du_i. The magnitude is the explicit positive normalization times ∫ Q^(-11/2)dμ. Subdivide adaptively using dyadic boxes in v_i=√(1-u_i). Every box has exact Q minimum ℓ and maximum h at its 16 corners. Its μ-mass and first two scaled moments of Q are rational, since the products Hc, Hc Q, Hc Q² have nonnegative Bernstein coefficients of separate degrees 3,4,5. Their local integrals reduce to the fourfold coefficient contraction with one-dimensional rational weights
∫_{v_-}^{v_+} 2 v^(2(d−k)+2)(1−v²)^k dv.
The replay performs the contractions after clearing common denominators to integers. It does not expand a high-degree global tensor series.

On each box let μ₁ be its conditional Q mean and σ² its variance. For the upper bound, take the two nodes ℓ and q+=μ₁+σ²/(μ₁−ℓ), with the unique weights matching mass and the first two moments. Hermite interpolation of f(s)=s^(-11/2), matching at ℓ and twice at q+, has remainder f'''(ξ)(s−ℓ)(s−q+)²/6≤0, so the exact expectation is bounded by this two-node quadrature from above. Similarly the right endpoint h and q−=μ₁−σ²/(h−μ₁) give a lower bound; all nodes are certified in [ℓ,h]. The proof uses f'''<0, not an asymptotic Gaussian error model. The chart normalization can be folded into evaluating (U0 Q)^(-11/2), bounded with integer square roots and directed rounding. Round each cell's normalized lower and upper estimates outwards to 10^(-10) before summing, preserving the rational certificate.

For practical box choice the script uses floating-point comparisons of estimated enclosure widths, picks one split at a time, and stops at 1800 dyadic leaves. No decision of the proof depends on those floating-point estimates: the partition is a disjoint full cover by construction for *any* split choices, and the full resulting leaf set is re-evaluated with exact arithmetic and internally verified moment, node and unit conditions. A final exact assertion checks the interval lies inside [-3.91,-3.48]. Last digits of the tighter displayed endpoints refer to the recorded run, approximately 9.1 seconds including polynomial data generation and verification; platform-dependent greedy ties can yield a different exact partition.

Exact replay with the pinned graph imports, SymPy/Fraction for exact computation and NumPy only for uncertified allocation (the final interval is independently bounded):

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
print('min/max scaled Bernstein',S.N(m),max(Bcoef.values()),'spread bound',S.N(m**(-S.Rational(11,2))))
nu=S.Rational(11,2)
def beta(i):return S.factorial(i)/S.prod(nu-k for k in range(1,i+2))
lo=S.Rational(1000**16,16)*u0**(-nu)*prod(scale)*sum(h*prod(scale[j]**i*beta(i) for j,i in enumerate(k)) for k,h in H.items())
print('positive absolute baseline',S.N(lo,16))

import numpy as np

from math import comb
from functools import lru_cache
from heapq import heappush,heappop
cs=scale
qcoef={k:S.Rational(v,u0)*prod(cs[i] for i,j in enumerate(k) if j) for k,v in Dct.items()}
hcoef={k:H[k]*prod(cs[j]**i for j,i in enumerate(k)) for k in H}
def conv(H,Q):
 out={}
 for k,v in H.items():
  for l,q in Q.items():
   j=tuple(i+m for i,m in zip(k,l));out[j]=out.get(j,0)+v*q
 return out
h1=conv(hcoef,qcoef);h2=conv(h1,qcoef)
def dense(a,d):
 T=np.zeros((d+1,)*4)
 for k,v in a.items():T[k]=float(v)
 return T
T0,T1,T2,Q=[dense(c,d) for c,d in [(hcoef,3),(h1,4),(h2,5),(qcoef,1)]]
fac=float(S.Rational(1000**16,16)*u0**(-nu)*prod(cs))
# each interval key (j,k) encodes [j/2**k,(j+1)/2**k].
@lru_cache(None)
def basis(j,k,d):
 a=j/2**k;b=(j+1)/2**k
 # avoid cancellation: 7-point Gaussian integrates polynomial to exact order,
 # endpoints evaluated only for the heuristic allocation.
 xx,ww=G
 v=(a+b)/2+(b-a)*xx/2
 return np.array([np.sum(ww*2*v**(2*(d-r)+2)*(1-v*v)**r)*(b-a)/2 for r in range(d+1)])
G=np.polynomial.legendre.leggauss(8)
def mass(box,d,T):
 A,B,C,D=(basis(j,k,d) for j,k in box)
 return np.einsum('i,j,k,l,ijkl',A,B,C,D,T)
@lru_cache(None)
def qpoint(c):
 a,b,c,d=(np.array([(j/2**k)**2,1-(j/2**k)**2]) for j,k in c)
 return np.einsum('i,j,k,l,ijkl',a,b,c,d,Q)
def estimate(box):
 qv=[qpoint(tuple((j+t,k) for (j,k),t in zip(box,c))) for c in product((0,1),repeat=4)]
 lo=min(qv);hi=max(qv)
 m=mass(box,3,T0);mu=mass(box,4,T1)/m
 var=max(0,mass(box,5,T2)/m-mu**2)
 elo=var/(mu-lo); ehi=var/(hi-mu)
 plo=elo/(elo+mu-lo);phi=ehi/(ehi+hi-mu)
 lower=fac*m*(phi*hi**(-5.5)+(1-phi)*(mu-ehi)**(-5.5))
 upper=fac*m*(plo*lo**(-5.5)+(1-plo)*(mu+elo)**(-5.5))
 return lower,upper
def split(box,i):
 j,k=box[i]
 return tuple(box[:i]+((2*j+t,k+1),)+box[i+1:] for t in (0,1))
start=((0,0),)*4; lo,hi=estimate(start)
heap=[(lo-hi,start,lo,hi)]
for it in range(1,1800):
 _,box,a,b=heappop(heap)
 tests=[]
 for d in range(4):
  cs=split(box,d); es=tuple(estimate(c) for c in cs)
  tests.append((sum(y-x for x,y in es),cs,es))
 _,cs,es=min(tests)
 lo+=sum(x for x,y in es)-a; hi+=sum(y for x,y in es)-b
 for c,(x,y) in zip(cs,es):heappush(heap,(x-y,c,x,y))
 if it+1 in (64,128,256,512,1024,1800):print('adaptive heuristic',it+1,lo,hi,flush=True)

from fractions import Fraction as F
from math import gcd,isqrt,lcm
def Ft(x):
 x=S.Rational(x);return F(int(x.p),int(x.q))
def pack(X):
 d=lcm(*(x.denominator for x in X))
 return tuple(x.numerator*(d//x.denominator) for x in X),d
def dense_exact(p,d):
 return pack(tuple(Ft(p.get(k,0)) for k in product(range(d+1),repeat=4)))
T0e,T1e,T2e,Qe=[dense_exact(c,d) for c,d in [(hcoef,3),(h1,4),(h2,5),(qcoef,1)]]
@lru_cache(None)
def be(j,k,d):
 a=F(j,2**k);b=F(j+1,2**k)
 X=[]
 for l in range(d+1):
  X.append(sum(F(2*(-1)**r*comb(l,r),2*(d-l+r)+3)*(b**(2*(d-l+r)+3)-a**(2*(d-l+r)+3)) for r in range(l+1)))
 return pack(tuple(X))
def cone(ABCD,T):
 A,B,C,D=[a for a,b in ABCD]
 coeff,den=T
 nz=len(D); ny=len(C); nx=len(B)
 j=0; val=0
 for u in A:
  a=0
  for v in B:
   b=0
   for w in C:
    c=sum(q*x for q,x in zip(D,coeff[j:j+nz]));j+=nz
    b+=w*c
   a+=v*b
  val+=u*a
 return F(val,den*prod(b for a,b in ABCD))
@lru_cache(None)
def qpe(c):
 L=[]
 for j,k in c:
  a=F(j,2**k)**2
  L.append(pack((a,1-a)))
 return cone(L,Qe)
def me(box,d,T):
 return cone([be(j,k,d) for j,k in box],T)
def ff(x,side):
 # Certified bound on (u0*x)^(-11/2).
 x=int(u0)*x; M=10**30
 s=isqrt((x.numerator*M*M)//x.denominator)
 assert s>0
 return F(M,s+(1 if side<0 else 0))/x**5
scale_out=10**10
RE=Ft(S.Rational(1000**16,16)*prod(scale))
sumlo=sumhi=0
for _,box,_,_ in heap:
 QV=[qpe(tuple((j+t,k) for (j,k),t in zip(box,c))) for c in product((0,1),repeat=4)]
 ql=min(QV);qu=max(QV)
 h0=me(box,3,T0e); mu=me(box,4,T1e)/h0
 var=me(box,5,T2e)/h0-mu**2
 assert ql<mu<qu and var>=0
 v0=var/(mu-ql);v1=var/(qu-mu)
 p0=v0/(v0+mu-ql);p1=v1/(v1+qu-mu)
 assert ql<=mu-v1<=mu+v0<=qu
 flo=RE*h0*(p1*ff(qu,-1)+(1-p1)*ff(mu-v1,-1))
 fhi=RE*h0*(p0*ff(ql,1)+(1-p0)*ff(mu+v0,1))
 sumlo+=(flo*scale_out).__floor__();sumhi+=(fhi*scale_out).__ceil__()
print('certified',F(sumlo,scale_out),F(sumhi,scale_out),len(heap))
assert F(348,100)<F(sumlo,scale_out)<F(sumhi,scale_out)<F(391,100)

```

Independent replay reproduced the identical exact interval with 1,800 leaves. Use `PYTHONPATH=code` from the checkout root.
