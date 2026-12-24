# A nonzero transverse residue after complete radial Beta integration

This strengthens the order-five K-divisor pole of the actual strict six-loop bare radial reduction in [the companion certified reduction](physical_six_loop_K43_radial_beta_reduction.md). It addresses only the transverse one-variable fibre with the other K4,3 shape coordinates held fixed; no claim of failure of general multivariate IBP or equality of final integrated values is made.

Use projective K4,3 shape coordinates (x,2,...,12), with the same fixed physical source and determinant convention. This is a legitimate affine chart (e.g. fix its final coordinate 12), or can be rescaled to the simplex. Its braced projective volume restricts with only a nonzero constant factor for the affine chart. Set s=x−x0 with x0=−839174/88491, K=265473s, U0(s)=U0(0)(1+ks). Here k= C_01ᵀ M0(x0)^(-1) C_01 by the rank-one determinant lemma. Since M0(x0) invertible, all c_j(s) of the bare five-term signed Beta expansion are analytic locally. Omitting fixed nonzero universal factors, its shape density is
U0(s)^(-3/2) Σ_(j=1)^5 B(3/2,j) c_j(s) [U0(s)/K(s)]^j.
The coefficient of s^(-1), divided by the common nonzero analytic sheet factor U0(0)^(-3/2), is exactly
Σ_(j=1)^5 B(3/2,j) U0(0)^j/(265473)^j · [s^(j−1)] c_j(s)(1+ks)^(j−3/2).
Nothing about the location or order of the pole is estimated numerically.

The c_j jets through s^4 are recomputed by the actual signed hafnian/current formula in the truncated polynomial ring mod p=1000003. The inverse update is M(s)^(-1)=M(0)^(-1)−[s/(1+ks)]wwᵀ, w=M(0)^(-1) C_01. Modulo p, all units needed are nonzero. The exact contributions for j=1,...,5 are (292478,454789,976356,910923,797495), sum 432032, therefore the rational normalized transverse residue is not zero.

Consequently on this fixed transverse fibre no sum of standard U0-only scalar K4,3 integrands plus an exact meromorphic *one-variable* derivative can reproduce the actual radial reduction: the scalar forms are holomorphic near this K root (including any fixed half-integer U0 sheet), and an exact meromorphic one-form has zero residue. This is stricter than a pole-order comparison on a fixed fibre. In the full shape space a residue is a differential form on K=0 and can itself be altered by transverse/tangential decomposition and exact terms on that divisor. The result therefore does not preclude the wider IBP program or determine arithmetic of the complete real period.

Exact replay:

```python

from htk.graph import Graph
from itertools import combinations
from functools import lru_cache
from math import prod
p=1000003
def inv(M):
 n=len(M);A=[[x%p for x in row]+[int(i==j) for j in range(n)] for i,row in enumerate(M)]
 D=1
 for j in range(n):
  k=next(i for i in range(j,n) if A[i][j])
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;A[j]=[x*pow(v,-1,p)%p for x in A[j]]
  for i in range(n):
   if i!=j and A[i][j]:
    w=A[i][j];A[i]=[(x-w*y)%p for x,y in zip(A[i],A[j])]
 return [r[n:] for r in A],D%p
def determinant(M):
 A=[[x%p for x in row] for row in M];n=len(A);D=1
 for j in range(n):
  k=next((i for i in range(j,n) if A[i][j]),None)
  if k is None:return 0
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;w=pow(v,-1,p)
  for i in range(j+1,n):
   if A[i][j]:
    m=A[i][j]*w%p
    for l in range(j+1,n):A[i][l]=(A[i][l]-m*A[j][l])%p
 return D%p
def tr(A):return list(zip(*A))
def mul(A,B):return [[sum(x*y for x,y in zip(r,c))%p for c in tr(B)] for r in A]

from itertools import combinations
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
g=Graph(8,E);C=g.cycle_matrix(); n=len(C);R=[i for i,e in enumerate(E) if e in {(0,4),(1,5),(3,5),(0,6),(2,6),(1,7)}]
g0=[int(i in R) for i in range(12)]+[pow(1000,-1,p)]
c=[[r[-1]] for r in C];Cx=[r[:-1] for r in C]
def detpair(t):
 M=mul([[c*te for c,te in zip(r,t)] for r in Cx],tr(Cx));U=determinant(M)
 X=[r[:] for r in M]
 for i in range(n):
  for j in range(n):X[i][j]=(X[i][j]+c[i][0]*c[j][0])%p
 return M,U,(determinant(X)-U)%p
def poly(A,B):
 C=[0]*(len(A)+len(B)-1)
 for i,a in enumerate(A):
  for j,b in enumerate(B):C[i+j]=(C[i+j]+a*b)%p
 return C
def run(t):
 M,U,K=detpair(t);Mi,_=inv(M)
 V=mul(Mi,c); v=[x[0] for x in mul(tr(C),V)]
 K0=mul(mul(tr(C),Mi),C)
 d=mul(Cx,[[(te*g0[i])%p] for i,te in enumerate(t)])
 w=[x[0] for x in mul(mul(tr(C),Mi),d)]
 y=[(g0e-we)%p for g0e,we in zip(g0,w)]
 H=[[y[i],-y[-1]*v[i]%p] for i in range(12)]
 @lru_cache(None)
 def haf(I):
  if not I:return [1]
  a,*J=I;out=[0]*(len(I)//2+1)
  for k,b in enumerate(J):
   q=poly([K0[a][b],-v[a]*v[b]%p],haf(tuple(J[:k]+J[k+1:])))
   out=[(a+b)%p for a,b in zip(out,q)]
  return out
 Q=[0]*10
 for I in combinations(range(12),6):
  J=tuple(j for j in range(12) if j not in I)
  a=determinant([[r[i] for i in I] for r in C]);b=determinant([[r[j] for j in J] for r in C])
  if not a*b:continue
  A=((-1)**sum(i>j for i in I for j in J)*a*b)%p
  B=haf(I)
  for j in J:B=poly(B,H[j])
  Q=[(a+A*b)%p for a,b in zip(Q,B)]
 print('tuple',t,'U,K',U,K,'c',Q)
 assert Q[0]==0
 return Q

from fractions import Fraction as F
def fmod(a):
 a=F(a);return a.numerator*pow(a.denominator,-1,p)%p
def binomf(a,k):
 x=F(1)
 for j in range(k):x*=F(a-j,j+1)
 return fmod(x)
L=5
def J(a):return [a]+[0]*(L-1)
def ja(a,b):return [(x+y)%p for x,y in zip(a,b)]
def jm(a,b):return poly(a,b)[:L]
def js(a,k):return [x*k%p for x in a]
def pm(A,B):
 out=[J(0) for _ in range(len(A)+len(B)-1)]
 for i,a in enumerate(A):
  for j,b in enumerate(B):out[i+j]=ja(out[i+j],jm(a,b))
 return out
t=[fmod(F(-839174,88491))]+list(range(2,13))
M,U,K=detpair(t); assert K==0
Mi,_=inv(M);e=[[r[0]] for r in Cx]
w=mul(Mi,e);ke=mul(tr(e),w)[0][0]
MM=[[ja(J(Mi[i][j]),[0]+[-w[i][0]*w[j][0]*pow(-ke,k,p)%p for k in range(4)]) for j in range(n)] for i in range(n)]
def sumj(q):
 r=J(0)
 for a in q:r=ja(r,a)
 return r
def app(A,x):return [sumj(jm(a,b) for a,b in zip(r,x)) for r in A]
def proj(x):return [sumj(js(b,a) for a,b in zip(r,x)) for r in tr(C)]
d=[js(ja(J(sum(r[i]*t[i]*g0[i] for i in range(12))%p),[0,r[0]*g0[0]%p,0,0,0]),1) for r in Cx]
v=proj(app(MM,[J(x[0]) for x in c])); xd=proj(app(MM,d))
y=[ja(J(a),js(b,-1)) for a,b in zip(g0,xd)]
H=[[y[i],js(jm(y[-1],v[i]),-1)] for i in range(12)]
A0=[proj(app(MM,[J(x) for x in q])) for q in tr(C)]
@lru_cache(None)
def hh(I):
 if not I:return [J(1)]
 i,*R=I;out=[J(0) for _ in range(len(I)//2+1)]
 for k,j in enumerate(R):
  Q=pm([A0[i][j],js(jm(v[i],v[j]),-1)],hh(tuple(R[:k]+R[k+1:])))
  out=[ja(a,b) for a,b in zip(out,Q)]
 return out
Q=[J(0) for i in range(10)]
for I in combinations(range(12),6):
 R=tuple(i for i in range(12) if i not in I)
 a=determinant([[r[i] for i in I] for r in C]);b=determinant([[r[i] for i in R] for r in C])
 if not a*b:continue
 g=(-1)**sum(i>j for i in I for j in R)*a*b
 w=hh(I)
 for j in R:w=pm(w,H[j])
 Q=[ja(a,js(b,g)) for a,b in zip(Q,w)]
result=0;terms=[]
for j in range(1,6):
 B=fmod(F(1,1)*__import__('math').factorial(j-1)/__import__('functools').reduce(lambda a,b:a*b,(F(3,2)+k for k in range(j)),F(1)))
 tj=jm(Q[j],[binomf(F(j)-F(3,2),k)*pow(ke,k,p)%p for k in range(L)])[j-1]
 v=B*tj*pow(U,j,p)*pow(265473,-j,p)%p
 terms.append(v);result=(result+v)%p
print('jets c0',Q[0],'at K root', [a[0] for a in Q])
print('transverse residue terms',terms,'sum',result)
assert result

```

The exact replay in this note was independently rerun. No new complete numerical or closed-form evaluation is inferred.
