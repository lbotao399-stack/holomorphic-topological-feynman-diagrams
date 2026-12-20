# Universal compact CRT bounds and an independent pinned h=25 exponential fibre

Fixed beta=1, d=(1,2,3). This note gives exact bivariate denominator reductions, a smaller primitive box, and an exact characteristic-zero order-eleven identity evaluated at h=25. The relation involves h-derivatives evaluated there, with the outer integration variable κ still symbolic. Its reconstructed primitive and coefficients were verified by an independent 119-node exact replay; it does not supply a global rational adjoint in h or change the pinned physical scalar-order interval 14–18.

## Exact bivariate reductions

For each quadratic g_i=a_i x²+b_i x+c_i and a linear polynomial Lx+M, the reduced inverse of Lx+M modulo g_i is
[-a_i L x+a_i M−b_i L]/[a_i M²−b_iLM+c_iL²].
The inverse of g_i′ modulo g_i is g_i′/D_i, D_i=b_i²−4a_ic_i. With G_i=f/g_i, let p_i=G_i^(-1) mod g_i obtained by multiplying the inverses of g_j−g_i. Then the exact compact primitive numerator for N is
U=Σ_i G_i [−2 N p_i² g_i′/D_i mod g_i],
A=(N−U′ f+U f′/2)/f.
The following QQ(h,κ) replay uses this rule and checks exact divisibility. The *least common reduced denominator* factor sets, up to nonzero scalars, and maximal separate numerator bidegrees are
- H geometric: B=h² κ ∏(h−d_i²)∏D_i; max degrees (h,κ)=(9,8).
- K geometric κ: A=h κ²∏(κ−d_i)∏D_i; max degrees (8,10).
- corrected marked derivative ∇κ r_K: D_3 alone; max degrees (3,3).
The scalar twist 1−1/(2κ) does not introduce any new factor. Independent numerator-vs-own-denominator degree comparison gives genuine growth pairs (h,κ): H=(−1,1), K=(1,−1), U=(1,1). The shared-denominator numerator bounds differ from the individual reduced numerator bounds above; for H the common numerator h degree is 10.

## Generic compact primitive bounds

At κ=0, the compact gauge with exponents (0,0,0,0,1) is logarithmic; the twisted residue eigenvalues are −1/2 twice, −2 once and −3 twice by exact bivariate reduction and Laurent leading coefficients. In particular no positive integer resonance can expand a primitive pole. At each fixed nonzero κ=d_i and at each root of a D_i the compact h-generic geometric monodromy is one Picard–Lefschetz transvection, and the six residue matrices in the displayed raw frame **square to zero identically** by the generic QQ(h) polynomial quotient replay appended below. Scalar twists are regular there. The same nilpotence was independently replayed in exact QQ on h=25. The marked-residue-zero five-frame retains one infinity residue direction; ‘compact’ in the file label means the marked-pair reduction, not rank-four compact curve cohomology. At κ=∞ the raw A matrix is O(1/κ), by the exact bidegree bound, while the twist has scalar leading +1; outer exact differentiation therefore preserves the valuation at infinity.

The rows q_0,…,q_11 have a common κ denominator (κ∏D_i)^13 and no κ−d_i poles; their κ-infinity growth is at most 16. Indeed c has κ-growth ≤3, each H differentiation adds at most 1 and one pole order (differentiating a D_i factor in h adds at most one), and the corrected marked derivative starts with D3 denominator and κ-growth ≤1. The latest C derivative depth is 13. In the stable zero gauge the input pole order increases by at most one. Thus a rational exact primitive needs only denominator δ=κ^13∏D_i^12 with κ-degree 85, and numerator degree at most 101 (and no fixed κ−d_i poles). This is the 510-column exact box, not inferred from fitted rank.

Use S=B^13 A to clear all rows. It has degree ≤102 in κ, so every scalar cleared coefficient is degree ≤118 in κ, and a reconstructed fibre identity is certified by exact evaluation at 119 distinct good κ values. In h, B has degree11, A degree7. The corrected starting row has h-growth ≤2 and all H derivatives reduce the bound by at least one because the H matrix is O(h^-1). Hence cleared q-columns have h-degree at most 152. For primitive columns, δ has h-degree72 and A_κ has h-growth ≤1, so after clearing S the h-degree is at most 79. Thus a single 521-column rational minor can use denominator degree ≤510·79+11·152=41962, and any Cramer numerator degree is ≤42035 (≤41962 for the eleven scalar Krylov coefficients). Very loose, but explicit and valid for unisolvent reconstruction. Prime checks alone do not substitute for the degree and exact identity verification.

## New fibre and CRT reconstruction scope

At h=25 and p=65521, the original 7-row solve, the earlier 675-column compact solve and the new 510-column exact Q(h)-bounded compact solve agree. Their exact-block/augmented ranks are 945/956, 675/686, 510/521. Monic E11 coefficient checksum in ascending order:
[64378,63295,13884,9188,49179,5506,1300,3318,21908,61975,64327,1].
The h=25 finite residue/stable-frame replay and exact box guarantee that the old characteristic-zero rank and monic-reduction logic applies, not merely that three unrelated modular fits agree.

The postprocessing script reconstructs exact primitive and eleven operator candidates jointly by normalized CRT. It intentionally treats stable reconstructions at additional primes only as diagnostics. The appended independent QQ evaluator reproduces the mod-65521 values at h=25, κ=7 for the initial row [39508,43282,47903,18491,63247] and eleventh derivative row [5917,56059,60635,40876,22933]. For a recovered vector, parse it with ast.literal_eval and apply `verify(k,[Q(a,b) for a,b in candidate])` at 119 distinct ordinary κ nodes, requiring every exact component to vanish. The exact sample degree bound above then proves the complete fibre relation. The full 521-entry candidate stabilized after 72 primes and was unchanged after six further primes. It subsequently passed the independent exact QQ check at all 119 κ nodes, proving the characteristic-zero h=25 identity. See the verified payload and harness below. The universal h operator and adjoint are still not reconstructed.

### Universal bivariate CRT replay
```python
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.fields import field
h,k=s.symbols('h k');K=s.QQ.frac_field(h,k)
R,x=ring('x',K); hh,kk=K.gens
g=[kk-b-c+(hh+b*c)*x-kk*hh*x*x for b,c in ((2,3),(1,3),(1,2))]
f=g[0]*g[1]*g[2]
def invlin(F,G):
 a,b,c=(G.get((i,),K.zero) for i in (2,1,0)); L,M=(F.get((i,),K.zero) for i in (1,0))
 out=(a*M-b*L-a*L*x)/(a*M*M-b*L*M+c*L*L)
 return R(out)
def rmd(u,g):return u.rem(g)
f1=[];bases=[]
for i,gi in enumerate(g):
 a,b,c=(gi.get((j,),K.zero) for j in (2,1,0))
 pr=R.one
 for j in range(3):
  if j!=i:pr=rmd(pr*invlin(g[j]-gi,gi),gi)
 G=f.exquo(gi);bases.append(G)
 f1.append((pr,rmd(-2*pr*pr*(2*a*x+b)/(b*b-4*a*c),gi)))
def reduce(N):
 U=sum((rmd(N*a,gi)*G for (_,a),gi,G in zip(f1,g,bases)),R.zero)
 A=(N-U.diff(x)*f+U*f.diff(x)/2).exquo(f)
 assert A.degree()<=4
 return [A.get((j,),K.zero) for j in range(5)]
def dt(F,t):return R.from_dict({m:c.diff(t) for m,c in F.items()})
if __name__=='__main__':
 for label,ns in [('H',[-x**i*dt(f,hh)/2 for i in range(5)]),('K',[-x**i*dt(f,kk)/2 for i in range(5)]),('U',[(g[0]+g[1])*f/2-(g[0]*g[1])**2/2])]:
  ans=[]
  for N in ns:
   r=reduce(N)
   ans.extend(r)
   print('finished',label,len(ans),flush=True)
  den=K.field.ring.one
  for v in ans:den=den.lcm(v.denom)
  D=s.factor(den.as_expr())
  print(label,'universal denominator',D,flush=True)
  print('degree bounds', max(v.numer.degree(0) for v in ans),max(v.numer.degree(1) for v in ans),flush=True)

```

### Modular prime and rational reconstruction replay
```python

import numpy as np
p=65521; H=16; n=16
inv=lambda x:pow(int(x)%p,-1,p)
def matinv(X):
 m=len(X); A=np.hstack((X.copy()%p,np.eye(m,dtype=np.int64)))
 for i in range(m):
  j=next(j for j in range(i,m) if A[j,i])
  A[[i,j]]=A[[j,i]]; A[i]=(A[i]*inv(A[i,i]))%p
  C=A[:,i].copy(); C[i]=0; A=(A-C[:,None]*A[i,:])%p
 return A[:,m:]
mul=lambda a,b:np.convolve(a,b)%p
def add(a,b):
 c=np.zeros(max(len(a),len(b)),dtype=np.int64)
 c[:len(a)]+=a;c[:len(b)]+=b
 return c%p
def dx(a):return (a[1:]*np.arange(1,len(a)))%p if len(a)>1 else np.zeros(1,dtype=np.int64)
mon=lambda j:np.eye(1,j+1,j,dtype=np.int64)[0]
def col(c):return np.pad(c,(0,11-len(c)))
half=inv(2)

def data(h,k):
 g=[np.array([k-b-c,h+b*c,-k*h])%p for b,c in ((2,3),(1,3),(1,2))]
 f=mul(g[0],mul(g[1],g[2])); fp=dx(f)
 def fd(z):
  r=np.zeros(7,dtype=np.int64)
  for i in range(3):r=add(r,mul(z,mul(g[(i+1)%3],g[(i+2)%3])))
  return r
 T=np.array([col(add(mul(dx(mon(i)),f),-half*mul(mon(i),fp))) for i in range(6)]+[col(mul(mon(i),f)) for i in range(5)]).T
 def rhs(F):return np.array([col(-half*mul(mon(i),F)) for i in range(5)]).T
 rc=col(half*add(mul(add(g[0],g[1]),f),-mul(mul(g[0],g[1]),mul(g[0],g[1]))))
 return T,rhs(fd(np.array([0,1,-k])%p))%p,rhs(fd(np.array([1,0,-h])%p))%p,rc%p
VI=matinv(np.array([[pow(i,j,p) for j in range(5)] for i in range(5)],dtype=np.int64))
def jet(h,k):
 arr=[data(h+i,k) for i in range(5)]
 ts=np.array([v[0] for v in arr]); ns=np.array([np.column_stack((v[1],v[3])) for v in arr]); 
 ts=(VI@ts.reshape(5,-1)).reshape(ts.shape)%p; ns=(VI@ns.reshape(5,-1)).reshape(ns.shape)%p
 assert not np.any(ts[4])
 X=[]; M=matinv(ts[0])
 for i in range(n):
  r=ns[i].copy() if i<5 else np.zeros_like(ns[0])
  for j in range(1,min(i+1,4)):r=(r-ts[j]@X[i-j])%p
  X.append((M@r)%p)
 A=(M@arr[0][2])[6:,:].T%p; A=(A-half*inv(k)*np.eye(5,dtype=np.int64))%p
 X=np.array(X)[:,6:,:]
 return X[:,:,:5].transpose(0,2,1),A,X[:,:,5]

def product(X,Y,N):
 return np.array([sum((X[j]@Y[i-j] for j in range(i+1)), start=np.zeros(X.shape[1:-1]+Y.shape[2:],dtype=np.int64))%p for i in range(N)])
def sc(p0,p1,P):
 R=(p0*P.copy())%p
 R[1:] = (R[1:]+p1*P[:-1])%p
 return R

def inputrows(h,k):
 B,A,U=jet(h,k)
 G1=np.array([k-5,h+6,-h*k]);G2=np.array([k-4,h+3,-h*k]);Gd=np.array([0,1,-k])
 Q=np.zeros((n,5),dtype=np.int64)
 Q[:3]=np.array([-mul(G1,G2),-add(mul(Gd,G2),mul(G1,Gd)),-mul(Gd,Gd)])%p
 c=k*Q%p
 def hd(c):
  m=len(c)-1
  return (c[1:]*np.arange(1,m+1)[:,None]+product(c,B,m))%p
 c1=hd(c); c2=hd(c1)
 r=(c[:-2]+4*sc(h,1,c1[:-1])+4*inv(3)*sc(h,1,sc(h,1,c2))+2*inv(3)*sc(h,1,U[:-2]))%p
 rows=[r[0]]
 for i in range(11):r=hd(r);rows.append(r[0])
 return np.array(rows), A

from concurrent.futures import ProcessPoolExecutor
from math import isqrt,gcd
import sympy as sy
def fibre(h0,prime):
 global H,p,half,VI
 H=h0;p=prime;half=inv(2)
 VI=matinv(np.array([[pow(i,j,p) for j in range(5)] for i in range(5)],dtype=np.int64))
 Ddeg=85
 m=Ddeg+17
 S=[]
 for k in range(1,p):
  d=[k,(H+6)**2+4*H*k*(k-5),(H+3)**2+4*H*k*(k-4),(H+2)**2+4*H*k*(k-3)]
  if k in [1,2,3] or any(t%p==0 for t in d):continue
  q,A=inputrows(H,k)
  logd=(13*inv(k)+12*sum((4*H*(2*k-s))*inv(t) for s,t in zip([5,4,3],d[1:])))%p
  dd=pow(k,13,p)*pow((d[1]*d[2]*d[3])%p,12,p)%p
  w=np.array([pow(k,j,p) for j in range(m)],dtype=np.int64)
  z=(np.arange(m)*inv(k)-logd)%p
  U=(np.eye(5,dtype=np.int64)[:,:,None]*z+A.T[:,:,None]+np.eye(5,dtype=np.int64)[:,:,None])%p
  E=((U*w)%p*inv(dd))%p
  S.append(np.hstack((E.reshape(5,-1),q.T)))
  if len(S)==m+15:break
 print('sampled',len(S),'points',flush=True)
 B=np.vstack(S); rank=0; drops=[]
 for j in range(B.shape[1]-1):
  nz=np.flatnonzero(B[rank:,j])
  if not len(nz): drops.append(j);continue
  v=rank+nz[0]; B[[v,rank],j:]=B[[rank,v],j:]
  b=B[rank,j:]*inv(B[rank,j])%p
  B[rank+1:,j:]=(B[rank+1:,j:]-B[rank+1:,j,None]*b)%p
  B[rank,j:]=b
  rank+=1
 assert not drops
 assert not np.any(B[rank:,-1])
 z=np.zeros(rank,dtype=np.int64)
 for j in reversed(range(rank)):z[j]=(B[j,-1]-B[j,j+1:rank]@z[j+1:])%p
 
 return [int(v) for v in z]
def rr(a,m):
 if a==0:return (0,1)
 z,w=m,a; g,j=0,1
 B=isqrt(m//2)
 while w>B:
  q=z//w; z,w=w,z-q*w; g,j=j,g-q*j
 if j<0:w,j=-w,-j
 return (w,j) if 0<j<=B and gcd(w,j)==1 else None
def at(y,p):return y[0]*pow(y[1],-1,p)%p
if __name__=='__main__':
 h=25;primes=list(sy.primerange(33540000,33554432))[::-1][:300]
 a=None;m=1; old=None
 with ProcessPoolExecutor(max_workers=6) as ex:
  for l in range(0,len(primes),6):
   P=primes[l:l+6];Y=list(ex.map(fibre,[h]*len(P),P))
   for p0,y in zip(P,Y):
    if a is None:a=[0]*len(y)
    if old is not None and all(at(v,p0)==w for v,w in zip(old,y)):
     # Independent prime agreement is diagnostic only; exact identity check still required.
     print('stable at extra prime',p0,flush=True)
    mi=pow(m,-1,p0);a=[v+m*(((w-v)%p0)*mi%p0) for v,w in zip(a,y)];m*=p0
   v=[rr(x,m) for x in a]
   print('batch',l+len(P),'bits',m.bit_length(),'reconstructed',sum(w is not None for w in v),flush=True)
   if all(w is not None for w in v):
    if old==v:
     print('VECTOR',v,flush=True);break
    old=v

```

### Independent exact QQ verifier
```python
# Run separately from the modular program so QQ arithmetic is explicit.
import numpy as np
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
Q=s.QQ; R,x=ring('x',Q)
H=25; N=14
def arr(x):return np.array(x,dtype=object)
def matinv(M):return arr(DomainMatrix([[Q(v) for v in row] for row in M],(len(M),len(M)),Q).inv().to_list())
VI=matinv([[i**j for j in range(5)] for i in range(5)])
I=np.eye(5,dtype=int).astype(object)
def data(h,k):
 gs=[R(k-b-c+(h+b*c)*x-k*h*x*x) for b,c in ((2,3),(1,3),(1,2))]
 f=gs[0]*gs[1]*gs[2]; fp=f.diff(x)
 def col(v):return [v.get((i,),Q.zero) for i in range(11)]
 T=arr([col(R(i*x**(i-1)*f-x**i*fp/2) if i else -fp/2) for i in range(6)]+[col(x**i*f) for i in range(5)]).T
 G=gs[1]*gs[2]+gs[0]*gs[2]+gs[0]*gs[1]
 def inp(z):return arr([col(-x**i*z/2) for i in range(5)]).T
 kc=inp((1-h*x*x)*G)
 rc=col(((gs[0]+gs[1])*f-(gs[0]*gs[1])**2)/2)
 return T,np.column_stack((inp(x*(1-k*x)*G),rc)),kc
def conv(X,Y,N):
 return arr([sum(X[j]@Y[i-j] for j in range(i+1)) for i in range(N)])
def sc(h,V):
 out=h*V.copy();out[1:]+=V[:-1];return out
def source(h,k):
 M=[data(h+i,k) for i in range(5)]
 TS=arr([v[0] for v in M]); NS=arr([v[1] for v in M])
 T=(VI@TS.reshape(5,-1)).reshape(TS.shape); B=(VI@NS.reshape(5,-1)).reshape(NS.shape)
 A0=matinv(T[0]); A=(A0@M[0][2])[6:,:].T-I/(2*Q(k))
 X=[]
 for i in range(N):
  Z=B[i].copy() if i<5 else 0*B[0]
  for j in range(1,min(i+1,4)):Z-=T[j]@X[i-j]
  X.append(A0@Z)
 XX=arr(X)[:,6:,:]; B=XX[:,:,:5].transpose(0,2,1); U=XX[:,:,5]
 g1=R(k-5+(h+6)*x-h*k*x*x);g2=R(k-4+(h+3)*x-h*k*x*x); dg=R(x-k*x*x)
 C=arr([[(k*v).get((i,),Q.zero) for i in range(5)] for v in [-g1*g2,-dg*(g1+g2),-dg**2]+[R.zero]*(N-3)])
 def hd(c):
  m=len(c)-1;return c[1:]*arr(list(range(1,m+1)))[:,None]+conv(c,B,m)
 C1=hd(C);C2=hd(C1)
 y=C[:-2]+4*sc(h,C1[:-1])+Q(4,3)*sc(h,sc(h,C2))+Q(2,3)*sc(h,U[:-2])
 rows=[y[0]]
 for _ in range(11):y=hd(y);rows.append(y[0])
 return arr(rows),A
def horner(z,k):
 b=Q.zero
 for c in reversed(z):b=b*k+c
 return b
def verify(k,coeff):
 q,A=source(H,k)
 ks=[(H+b*c)**2+4*H*k*(k-b-c) for b,c in [(2,3),(1,3),(1,2)]]
 delta=k**13*s.prod(ki**12 for ki in ks)
 ll=Q(13,k)+12*sum(Q(4*H*(2*k-b-c),ki) for (b,c),ki in zip([(2,3),(1,3),(1,2)],ks))
 m=102
 W=arr([horner(coeff[i*m:(i+1)*m],k)/delta for i in range(5)])
 Wr=arr([horner([j*coeff[i*m+j] for j in range(1,m)],k)/delta for i in range(5)])-ll*W
 y=Wr+W@A+W
 return q[11]-y-arr(coeff[-11:])@q[:11]
if __name__=='__main__':
 q,A=source(25,7)
 p=65521
 mod=lambda x:int(x.numerator)*pow(int(x.denominator),-1,p)%p
 print('Q first row h25 k7',list(map(mod,q[0])))
 print('Q eleventh derivative h25 k7',list(map(mod,q[11])))

```

## Verified characteristic-zero h=25 payload and run

Concatenate the full literal contents of these two shared notes with no newline, space or separator:
- [Payload part 1](MIXED_FOUR_TERMINAL_EXPONENTIAL_H25_payload1.txt) (40,000 characters)
- [Payload part 2](MIXED_FOUR_TERMINAL_EXPONENTIAL_H25_payload2.txt) (36,028 characters)

Then use the base64-zlib decode below. Decoded SHA-256: b58a6cf22443757c90b826d066c304efc94d92b5af75bf789dc04be8dc495c3a. Entries 0–509 are outer primitive coefficients in coordinate-major, ascending monomial order; entries 510–520 are **negatives** of the monic E11 scalar coefficients, in ascending derivative order. Each entry is a reduced signed numeral/positive denominator pair. This file is an exact fixed h fibre, not a reconstruction of the h-dependent coefficient functions. Verified scalar numerators/denominators have 141–158/141–164 decimal digits; i.e. their large size is genuine, not caused by a loose modular prime set.

The [standalone exact verifier](MIXED_FOUR_TERMINAL_EXPONENTIAL_H25_replay.py) loads both payload parts adjacent to the script. For a manual run, define the independent QQ evaluator above, omit its smoke-test main, and append:
```python
import base64,zlib,ast,hashlib
from concurrent.futures import ProcessPoolExecutor
# encoding = literal concatenation of the two payload notes
orig=zlib.decompress(base64.b64decode(encoding))
assert hashlib.sha256(orig).hexdigest()=='b58a6cf22443757c90b826d066c304efc94d92b5af75bf789dc04be8dc495c3a'
candidate=ast.literal_eval(orig.decode())
assert len(candidate)==521
V=[Q(a,b) for a,b in candidate]
def task(k):return k,all(not a for a in verify(k,V))
good=[k for k in range(4,200) if all((H+b*c)**2+4*H*k*(k-b-c) for b,c in [(2,3),(1,3),(1,2)])][:119]
with ProcessPoolExecutor(max_workers=6) as ex:
 for k,done in ex.map(task,good,chunksize=2):assert done,k
print('exact 119-node QQ identity passes')
```

## Generic nilpotent nonzero-residue replay

Append the following to the definitions of the universal bivariate CRT block (before its main or after it). All six matrices square to zero; the square check is of residue matrices, not merely of local monodromy eigenvalues. Use the previous zero-gauge residue charpoly separately.

```python
K2=s.QQ.frac_field(h); R2,k2=ring('k',K2); h2=K2.gens[0]
def convert(P):return R2.from_dict({(j,):sum(co*h2**i for (i,j2),co in P.items() if j2==j) for j in range(P.degree(1)+1)})
M=[reduce(-x**i*dt(f,kk)/2) for i in range(5)]
for F in [k2-i for i in range(1,4)]+[(h2+b*c)**2+4*h2*k2*(k2-b-c) for b,c in [(2,3),(1,3),(1,2)]]:
 V=[]
 for row in M:
  vr=[]
  for v in row:
   nn,dd=convert(v.numer),convert(v.denom)
   d0=dd.rem(F)
   if d0:vr.append(R2.zero);continue
   dd=dd.exquo(F); d=dd*F.diff(k2)
   G,A,B=d.gcdex(F)
   assert G*d+A*F==B and B.degree()==0
   vr.append((nn*G/B).rem(F))
  V.append(vr)
 sq=[[sum((V[i][k]*V[k][j] for k in range(5)),R2.zero).rem(F) for j in range(5)] for i in range(5)]
 assert not any(a for row in sq for a in row)
 print('nilpotent squared zero',F,flush=True)

```
