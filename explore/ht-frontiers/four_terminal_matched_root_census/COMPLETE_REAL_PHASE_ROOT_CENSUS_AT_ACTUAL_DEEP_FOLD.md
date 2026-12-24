# Complete real-root census at the actual deep finite fold

Scope now proved: eta=49/240 and |delta−.0035734998067|<=3e−8 has at most two negative phase roots counted with multiplicity. At the separately interval-certified physical fold in this delta interval, phase −59.72768118008±1.5e−5, the negative root is precisely the existing strict double root and there is no other negative real root. The positive-root box result gives exactly one simple positive root in (631,633). H(0)>0. This establishes the complete real census at this actual fold, not at arbitrary negative folds nor across the open canonical gaps. Orientation at fixed eta follows independently from ∂_delta H>0 and H_phase,phase>0: locally exactly two simple negative roots below the fold delta, none above, using this exclusion bound; the positive root persists.

## Proof

Let μ_q(x)=1/[π sqrt(x(1−x))(1−qx)^(3/2)] and Φ(w)=integral exp(wx) Sum_j U_j(x) w^j μ_q(x)dx. For s>=0 put F_−(s)=sH(−s); then F_−'(s)=Φ(−s). Write f(s)=exp(s)Φ(−s)=sum b_n s^n/n!; this is entire. Its first coefficients are direct integrals b_n=integral Sum_{j<=min(3,n)}(−1)^j (n)_{fall j} U_j(x)(1−x)^(n−j) μ_q dx. Directed startup proves b0>0 and b1,b2,b3<0 on the stated eta slice. For n>=3, integrate each j times by parts to obtain b_n=integral (1−x)^n D(x) dx, D=Sum_j(−∂x)^j(U_j μ_q). At x=0 source U_j divisible by x^j, so boundary derivatives O(x^(1/2)) or better. At x=1 relevant products are O((1−x)^(n−j+1/2)), which vanish; final integral is absolutely convergent. Exact polynomial factorization D=μ_q δ² x P /[(1−x)^3(1−qx)^3], P polynomial degree 8 in x. Its strict sign pattern is +−+ with exactly two crossings, verified on the broader box |eta−49/240|<=1e−5, |delta−.0035734998067|<=3e−8 by five rational x-slab Bernstein checks.

Put y=1−x and consider the finite signed density y³D(1−y), also sign +−+. Its moments b_n, n>=3, cannot contain a −,+,− triple: if their exponent shifts i<j<k supplied such signs, choose a,b,c>0 so y^i(a−b y^(j−i)+c y^(k−i)) vanishes at both density crossings. Such a,b,c exist by solving two linear equations with c=1; the middle polynomial has just one positive critical point, hence signs +−+. Its integral against the signed density is strictly positive, but the indicated moment sum would be negative. Since b3<0, signs of subsequent moments can change from negative to positive at most once. Thus f' has at most one positive zero counted with multiplicity, by dividing its series by a power strictly separating the nonzero negative and positive coefficients and differentiating; strict monotonicity shows simplicity of any one. Rolle then bounds f, and so F_−', by at most two positive zeros counted with multiplicities. Because F_−(0)=0, another exact Rolle count gives at most two positive zeros of F_− counted with multiplicity. H(−s)=F_−(s)/s preserves them for s>0.

## Exact density sign checker

Actual author EXIT0; five x-slab Bernstein sign words all+; +++++----; all−; ----+++++; all+. Run Python with pinned scaled_u.json.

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

# N_j = W^j (partial_x^j (mu U_j))/mu. Log derivative W L is polynomial.
q=(2-d)*(1-e*d)/2
W=x*(1-x)*(1-q*x)
L=-(1-x)*(1-q*x)/2+x*(1-q*x)/2+3*q*x*(1-x)/2
K=lambda p:Y.Poly(p,d,e,x)
W,L=map(K,(W,L));Wx=W.diff(x)
R=K(0)
for j,V in enumerate(A):
 N=K(V.as_expr())
 for h in range(j):N=W*N.diff(x)+(L-h*Wx)*N
 R+=(-1)**j * W**(3-j)*N
xmin=min(k for (i,h,k),c in R.terms());dmin=min(i for (i,h,k),c in R.terms())
print('density removable x, delta factors',xmin,dmin,'terms',len(R.terms()))
P=Y.Poly(sum(c*d**(i-dmin)*e**h*x**(k-xmin) for (i,h,k),c in R.terms()),d,e,x)
print('degree',P.degree_list())
p0=Y.factor(P.as_expr().subs(x,0));p1=Y.factor(P.as_expr().subs(x,1));print('end factors',p0,p1)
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

eta=F(49,240);d0=F('.0035734998067');r=F('.00000003');re=F('.00001')
dom=[(d0-r,d0+r),(eta-re,eta+re)]
Q={ijk:F(c) for ijk,c in P.terms()}
def cert_shape(a,b):
 T=bern_at(Q,dom+[(a,b)])
 B=[]
 for n in range(9):
  v=[V for (i,j,k),V in T.items() if k==n]
  lo,hi=min(v),max(v)
  B.append(1 if lo>0 else -1 if hi<0 else 0)
 return B
Xs=[F(0),F(1,50),F(3,100),F(99,100),F(999,1000),F(1)]
patterns=[]
for a,b in zip(Xs,Xs[1:]):
 B=cert_shape(a,b)
 patterns.append(B)
 print('density x Bernstein pattern',a,b,B,flush=True)
want=[[1], [1,-1], [-1], [-1,1], [1]]
from itertools import groupby
for B,K in zip(patterns,want):
 assert 0 not in B and [a for a,_ in groupby(B)]==K
print('PASS exact two signed D source crossings on entire deep parameter box')
```

## Exact startup checker

Actual author EXIT0 on the full δ strip at eta=49/240; run Python with pinned scaled_u.json and argument 0 for eta radius. Eight rational δ subdivisions. Directed moment-ratio construction and polynomial translation as in positive root proof.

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
from math import prod
CAP=16000; S=2**200
def iv(f):
 u=F(f)*S;return u.__floor__(),u.__ceil__()
def mul(a,b):
 v=[a[i]*b[j] for i in range(2) for j in range(2)];return min(v)//S,-(-max(v)//S)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def prodmom(T,n,p):
 V=iv(1)
 for i in range(p):V=mul(V,T[n+i])
 return V
def moment(T,n,p):
 V=(0,0)
 for i in range(p+1):V=add(V,mul(iv((-1)**i*comb(p,i)),prodmom(T,n,i)))
 return V
def rb(qv,N):
 z,b=qv.numerator,qv.denominator
 T=[None]*(N+6); R=(0,S)
 for n in range(CAP,-1,-1):
  a=2*(n+1)*b+2*n*z
  c=(2*n+1)*z
  U=(2*n+1)*b*S*S
  R=(U//(a*S-c*R[0]),-(-U//(a*S-c*R[1])))
  if n<=N+5:T[n]=R
 return T

def check(eta,d0,r,re):
 El,Eh=eta-re,eta+re
 q=lambda d,e:(2-d)*(1-e*d)/2
 Dlo,Dhi=d0-r,d0+r
 qL,qH=q(Dhi,Eh),q(Dlo,El)
 assert F('.0034')<=Dlo<=Dhi<=F('.02') and F('.204')<=El<=Eh<=F('.232')
 N=15; TL,TH=rb(qL,N),rb(qH,N)
 
 from collections import defaultdict
 for n in range(4):
  coeff=defaultdict(F)
  for j in range(min(n,3)+1):
   fall=prod(n-h for h in range(j))
   for (a,b,c,nu),val in A[j].terms():
    assert nu==0
    for i in range(a+1):
     C=F(val)*comb(a,i)*d0**(a-i)*(-1)**j*fall
     for jj in range(b+1):
      D=C*comb(b,jj)*eta**(b-jj)
      for p in range(c+1):coeff[i,jj,p+n-j]+=D*comb(c,p)*(-1)**p
  T={}
  for (i,jj,p),c in coeff.items():
   t=c*r**i*re**jj; old=T.get(p,(0,0))
   new=iv(t) if i==0 and jj==0 else iv(abs(t))
   if i==jj==0: A0=new
   elif i%2 or jj%2:A0=(-new[1],new[1])
   elif t>=0:A0=(0,new[1])
   else:A0=(-new[1],0)
   T[p]=add(old,A0)
  V=(0,0)
  for p,c in T.items():
   M=(max(0,moment(TH,0,p)[0]),moment(TL,0,p)[1])
   V=add(V,mul(c,M))
  print('negative derivative exponential combined Taylor',n,*(float(F(z,S)) for z in V),flush=True)
  assert V[0]>0 if n==0 else V[1]<0
 
 print('PASS startup coefficients +--- on whole deep box')
E=F(49,240);D=F('.0035734998067'); R=F('.00000003')
er=F(sys.argv[2]) if len(sys.argv)>2 else F(0)
split=8
for j in range(split):
 for h in range(split if er else 1):
  dd=D-R+R*(2*j+1)/split
  ee=E-er+er*(2*h+1)/split
  check(ee,dd,R/split,er/split)
print('PASS whole deep subdomain negative-derivative Taylor startup +---',R,er,flush=True)
```

Both exact pinned-source replay components independently exited successfully. The derivative density has the exact two sign changes on the certified deep parameter box; the four directed startup signs hold on the fixed-η slice needed for the all-real count. Use the separate [verified deep negative double-root identity](EXACT_DIRECT_ANGULAR_IDENTITY_AT_DEEP_49OVER240.md) and [positive-root box](UNIQUE_SIMPLE_POSITIVE_PHASE_ROOT_ON_TWO_ANCHOR_BOXES.md) to attain the bound at the physical fold.
