# Two more exact E11 fibres and a smaller universal coefficient box

Fixed β=1, d=(1,2,3), not source-collapse. Both h=16 and h=36 have now been reconstructed and checked over Q, in addition to [h=25](MIXED_FOUR_TERMINAL_EXPONENTIAL_H25.md). The global adjoint remains uncomputed and the physical 14–18 interval has not changed.

## Verified exact h=16 and h=36 files

Use the same 521-entry convention as the h25 CRT note: first 510 are the characteristic-zero primitive numerator coefficients (five coordinate rows, ascending powers); final 11 entries are the negatives of the monic scalar coefficients in ascending order, append monic 1. Concatenate the two listed literal notes without adding any separators, base64 decode, zlib decompress and parse as a Python literal. The decoded bytes have the stated SHA-256. The [standalone verifier](MIXED_FOUR_TERMINAL_EXPONENTIAL_THREE_FIBRES_replay.py) accepts the integer h as its only argument. Both independent cold replays passed all 119 exact rational κ checks. The degree bound in that verifier proves exact identities in κ independently of our newer improved bound.

| h | published payload parts | decoded SHA-256 |
|---|---|---|
|16|[part 1](MIXED_FOUR_TERMINAL_EXPONENTIAL_H16_payload1.txt), [part 2](MIXED_FOUR_TERMINAL_EXPONENTIAL_H16_payload2.txt)|2d05abe81fb5bc9aa05e87ff8e5e36ee29499718a0d98a9aecfab40bba0d71d3|
|36|[part 1](MIXED_FOUR_TERMINAL_EXPONENTIAL_H36_payload1.txt), [part 2](MIXED_FOUR_TERMINAL_EXPONENTIAL_H36_payload2.txt)|35e5f0fe94080652d2fa361e87f2b081ac5e5c3a4b8e439f2ac1bbd341066566|

The exact primitive recovered at h25 actually has numerator degree 87 and, relative to the original δ=κ¹³∏D_i^12, divisibility orders [14,14,15,16,17] at κ=0 along its five coordinates. Every component numerator is divisible by D1,D2 once. These are fibre-specific observations; the uniform bound below does not assume the extra D1,D2 divisibility.

## Independent local gauges prove the stronger generic degree bounds

At κ=0 use new local basis powers e=(0,0,0,1,2) multiplying the five raw forms x^j dx/Y. Read row/column transformations as B_ij→κ^(e_i−e_j) B_ij for H, and add e_i/κ to the K diagonal. Using the exact bivariate CRT from the earlier note, one obtains H holomorphic in this gauge, and the twisted K logarithmic residue characteristic polynomial
(λ+2)^3(2λ+1)^2/4.
For reproducibility, the H valuations in the **intermediate old** e=(0,0,0,0,1) frame were
```
[0,0,1,2,2]
[0,0,1,2,2]
[0,0,0,1,1]
[-1,-1,-1,0,1]
[0,0,0,0,0]
```
so adding shifts (0,0,0,1,1) to row exponents and subtracting them from column exponents makes all valuations ≥0. The corrected U valuations in the old gauge were (0,0,1,2,2), so correcting the fifth/fourth rows leaves them nonnegative. The C source is O(κ) because the coefficients of x^3,x^4 in −κ g1g2 have orders 2,3. All q_j are therefore holomorphic in the new stable gauge at zero, regardless of derivative depth. An exact primitive also has no poles there in this gauge: a putative pole of order m>0 would give a pole m+1 and (R−mI) is invertible for every positive integer m. Its raw coordinates 3,4 hence vanish to orders at least 1,2.

At κ∞ first change inner polynomial basis to (1,x,S,xS,S²), S=h x²−1. Exact CRT differentiation of this h-dependent basis gives the following κ-infinity growth matrices (ordinary geometric connection):
```
H:
[0,-1,1,1,1]
[-1,0,1,1,1]
[-1,-1,0,-1,0]
[-1,-1,-1,0,-1]
[-2,-2,-1,-1,0]
K:
[-1,-2,-1,-2,-1]
[-2,-1,-2,-1,-2]
[-3,-3,-1,-2,-1]
[-3,-3,-2,-1,-2]
[-3,-3,-2,-2,-1]
```
Use powers (-1,-1,0,0,0): every H entry then has growth ≤0 and every K entry at most −1 (including the κ derivatives of the powers). The scalar exponential twist retains leading +I. The C source grows at most κ³ in this frame by expanding g_i=−κS+[(h+b_ic_i)x−b_i−c_i]. The corrected U grows at most κ² since its raw κ growth is at most one and changing the powers can add at most one. Therefore every q_j and any exact primitive have growth bounded by κ³ in this frame. On transforming back to raw no coordinate grows faster, since all these basis powers are ≤0 and the polynomial change has κ-independent coefficients. These two gauges need not be used simultaneously: they give independent local bounds in the same raw rational frame.

At nonzero D_i nodes the previous nilpotent residue check applies and q up through q_11 has pole order ≤13 by the derivative depth. Consequently the exact primitive denominator is δ=∏D_i^12 (κ-degree 72), with numerator degree ≤75. Since κ=0 is ordinarily coprime to δ over Q(h), the three forced low-coordinate zeros give exactly 5·76−3=377 allowed primitive columns. There is no pole at fixed κ=d_i, since the RHS is holomorphic there and its residue is nilpotent.

## Sharper h reconstruction and certified modular check

The universal scalar clearing polynomial can now be reduced to
h^27 ∏(h−d_i²)^13 · κ² ∏(κ−d_i) · (∏D_i)^13.
Its κ-degree is 83, and the residual raw growth is at most three, hence a degree-86 identity; 87 exact ordinary κ checks suffice. Its h-degree is 144. Because q_j has h-growth ≤2−j, all cleared q-column h-degrees are ≤146. Primitive basis columns have h-growth at most −71 (δ h-degree72), hence cleared degree ≤73. Cramer minors with 377 primitive and 11 Krylov columns imply denominator/scalar numerator h-degrees ≤29127; a replaced primitive column permits bound 29200. This is a significant theoretical compression but still too large for economical naive h interpolation. In particular the three exact fibres do not determine the generic coefficients.

The h=25 p=65521 exact bounded test in this stricter box used 80 sample κ nodes and obtained rank 388 above exact block rank 377, with unchanged monic checksum [64378,63295,13884,9188,49179,5506,1300,3318,21908,61975,64327,1].

### Modular check code
```python

import numpy as np
p=65521; H=25; n=16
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
 return T,rhs(fd(np.array([0,1,-k])%p)),rhs(fd(np.array([1,0,-h])%p)),rc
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
Ddeg=72
m=Ddeg+4
S=[]
for k in range(1,p):
 d=[k,(H+6)**2+4*H*k*(k-5),(H+3)**2+4*H*k*(k-4),(H+2)**2+4*H*k*(k-3)]
 if k in [1,2,3] or any(t%p==0 for t in d):continue
 q,A=inputrows(H,k)
 logd=(12*sum((4*H*(2*k-s))*inv(t) for s,t in zip([5,4,3],d[1:])))%p
 dd=pow((d[1]*d[2]*d[3])%p,12,p)
 w=np.array([pow(k,j,p) for j in range(m)],dtype=np.int64)
 z=(np.arange(m)*inv(k)-logd)%p
 U=(np.eye(5,dtype=np.int64)[:,:,None]*z+A.T[:,:,None]+np.eye(5,dtype=np.int64)[:,:,None])%p
 E=(U*w*inv(dd))%p
 S.append(np.hstack((E.reshape(5,-1)[:,[i for i in range(5*m) if not (i//m==3 and i%m==0 or i//m==4 and i%m<2)]],q.T)))
 if len(S)==m+4:break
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
print('rank',rank,'exact-block',5*m-3,'ODE',[int(-v%p) for v in z[-11:]]+[1],flush=True)

```

### Universal checks

Use the bivariate CRT helper definitions from the prior bounds note before its main. The following short blocks respectively recheck the zero-gauge residue and infinity degree matrices without relying on numeric h.
```python
r=[reduce(-x**i*dt(f,kk)/2) for i in range(5)]
e=[0,0,0,1,2]
def leadk(F):
 if not F:return 99,K.zero
 n=min(m[1] for m in F.numer.monoms());d=min(m[1] for m in F.denom.monoms())
 a=sum(v*hh**m[0] for m,v in F.numer.items() if m[1]==n);b=sum(v*hh**m[0] for m,v in F.denom.items() if m[1]==d)
 return n-d,a/b
M=s.zeros(5)
for i in range(5):
 for j in range(5):
  v=r[i][j]*kk**(e[i]-e[j])+((e[i]-K(1)/2)/kk if i==j else 0)
  m,a=leadk(v);assert m>=-1
  if m==-1:M[i,j]=a.as_expr()
print(M,flush=True);print(s.factor(M.charpoly().as_expr()),flush=True)

```
```python
S=hh*x*x-1
for e in [(0,0,0,0,0),(0,0,1,1,2),(0,0,1,1,1),(0,0,-1,-1,-2)]:
 F=[K(kk**v)*P for v,P in zip(e,[R.one,x,S,x*S,S*S])]
 C=s.Matrix([[t.get((j,),K.zero).as_expr() for j in range(5)] for t in F])
 CI=C.inv()
 for t,label in [(hh,'H'),(kk,'K')]:
  # Differentiate basis in the new chart before branch-pole reduction.
  M=s.Matrix([[v.as_expr() for v in reduce(dt(P,t)*f-P*dt(f,t)/2)] for P in F])
  W=(M*CI).applyfunc(s.cancel)
  print(e,label,[[s.degree(s.fraction(v)[0],k)-s.degree(s.fraction(v)[1],k) if v else '-' for v in row] for row in W.tolist()],flush=True)

```
