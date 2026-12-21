# Implemented Laurent normal form and the direct 11-dimensional middle-extension gauge

Fixed source β=1, pinned d=(1,2,3). This is a further exact setup for the global E11 rational adjoint search, not a fixed-source order improvement. The [h=16,25,36 characteristic-zero fibers](MIXED_FOUR_TERMINAL_EXPONENTIAL_THREE_FIBRES.md) remain the completed rational materializations.

## Verified 50-coordinate Laurent replay

Use one global κ gauge e=(0,0,0,0,1), so the twisted κ-connection A has simple finite poles and A∞=I+C with C²=0. At a simple finite root a, write A=R/t+A0+A1 t+…, t=κ−a. For a source row q, the finite principal primitive coefficients v_−m are determined from highest pole down by
v_−m(R−mI)=q_−m−1−Σ_{s>m} v_−s A_{s−m−1}.
At κ∞ the polynomial primitive is solved independently (finite principal parts decay) by upper-triangular back substitution with leading matrix I+C. Then the actual output residue is
q_−1−v_reg(a) R−Σ_{m≥1} v_−m A_{m−1}.
Here v_reg(a) consists of the other-root principal parts and the polynomial primitive evaluated at a. The derivative term itself has zero residue identically. This implements the unique previously proved Hermite normal form while avoiding subtraction of large rational functions.

On the all-split fibre h=25,p=64013, the ten finite roots are [0,1,2,3,43905,20113,43292,20725,62846,1170]. Exact polynomial interpolation in κ uses only the already-proven degree bounds for q and A, so it is not a rational h fit. The 50×12 residue matrix had rank 11 and gave reproducing monic E11 coefficients
[14487,7877,10163,23162,37679,37824,50215,30726,39607,20481,45000,1].
An independent 377-column box solve at the same h,p gives exactly this checksum. Code below, excluding the preceding sampler definitions, can be pasted after loading the compact five-coordinate sampler and changing p to 64013.

## Why the middle gauge is 11-dimensional with explicit finite constraints

At each of the nine nonzero roots, the residue is rank-one nilpotent. For the normal simple differential v_a/t, the local analytic exactness condition is exactly v_a in the row image of R: the primitive's leading coefficient gives v_a=w_0 R, and all positive steps w_n(R+nI) can be solved uniquely, because the residue is nilpotent. A possible local meromorphic primitive with poles would create a higher pole and is impossible. Thus the nine finite roots contribute nine parameters (quadratic conjugates descend as rank-two K spaces). At κ=0 initially retain five unconstrained residue parameters, for a 14-dimensional K space.

For κ0, analytic primitive coefficients through n=3 are encoded by a single 20×20 block lower triangular matrix T. In row form
w_n(R+nI)+Σ_{i<n} w_i A_{n-1-i}=q_{n-1},  n=0,1,2,3.
The old stable gauge eigenvalues are −1/2 twice, −2 once, −3 twice; n=0,1 and n≥4 are invertible. The generic exact QQ(h) compatibility matrix
ker_left(R+2I) · A0 · ker_right(R+3I)
is identically zero (one by two). Consequently the free n=2 coefficient cannot alter the two n=3 obstructions. T has rank 17 over Q(h), and its cokernel is the three local resonance constraints, with no further analytic obstruction by the regular-singular Frobenius recurrence. The compatibility follows by the symbolic replay below, not merely by counting algebraic residue eigenvalues.

Restrict the q Laurent jet through q2 to the 14 normal parameters; this is a linear map C. The exact all-split modular test gives rank(T)=17 and rank([T C])=20 at h25,p64013. The minor certifies rank ≥20 generically in characteristic zero, independent of the choice of pivots on the rank-one lines; the row spaces of R over the quadratic quotients span those lines. This proves that the three restrictions are independent and the direct gauge is exactly 11-dimensional over Q(h). The old scalar cyclic rank-11 result independently shows that the actual jump generates all of this gauge. Its 11-dimensionality is therefore proved by an independent middle-extension calculation and is not a new physical minimal-order statement.

## Transport in a fixed small frame, not twelve escalating raw derivative jets

For a normal representative v=Σ_a v_a/(κ−a) and H=∂h+B, write the h-connection's local residue S_a and regular coefficient B_{a,0}. Then
Q2_a=a′ v_a+v_a S_a,
Q1_a=v_a′+v_a B_{a,0}+v_reg(a) S_a.
The prime on local v_a includes the derivative of the moving algebraic node; in K[κ]/F it is implemented by ∂h plus a′∂κ with a′=−F_h/F_κ. The double-pole primitive is w_a=Q2_a(R_a−I)^−1. Subtracting its exact derivative introduces simple poles only. Let P be the degree-at-most-one polynomial primitive for the part at κ∞ (only possible B pole at κ∞ in the global gauge has degree ≤2). Then the newly normalized residue is
Q1_a−w_a A_{a,0}−[Σ_{b≠a}w_b/(a−b)+P(a)]R_a.
For a representative N_F/F with a in the F factor, v_a=N_F(a)/F′(a) and the contribution of the *other* conjugate root in that same summand to v_reg(a) is N_F′(a)/F′(a)−N_F(a)F″(a)/(2F′(a)^2). For other factors use N_G(a)/G(a). Thus no algebraic-root selection is necessary in the generic implementation. The polynomial P follows from the first two κ-infinity coefficients of v and the leading three of B; its triangular solve uses I+C. This transport formula normalizes after every h derivative, with only m=1 finite subtraction. It is an exact 50-coordinate differential transport, restrictable to the 14 and then 11 parameter spaces, rather than recomputing primitives through order twelve. Materializing the complete global h-rational transport matrix and solving the adjoint still remain.

## Replays

The [standalone modular witness](MIXED_FOUR_TERMINAL_EXPONENTIAL_LAURENT_DIRECT_GAUGE_modular.py) and [generic exact resonance replay](MIXED_FOUR_TERMINAL_EXPONENTIAL_LAURENT_DIRECT_GAUGE_resonance.py) independently reproduce the 50-coordinate calculation and the rank 17/20 obstruction. The generic replay computes the compatibility matrix over the characteristic-zero rational-function field, not just on a modular sample.

After the compact five-row sampler through inputrows, H=25 and p=64013, paste:
```python
import sympy as sy
from math import comb
D=[np.array([(H+b*c)**2,-4*H*(b+c),4*H],dtype=np.int64) for b,c in [(2,3),(1,3),(1,2)]]
def pm(a,b):return np.convolve(a,b)%p
Dprod=pm(pm(D[0],D[1]),D[2]);Dq=np.array([1],dtype=np.int64)
for _ in range(13):Dq=pm(Dq,Dprod)
Da=pm(pm(pm(np.array([0,0,1]),np.array([-6,11,-6,1])),Dprod),np.array([1]))
# raw geometric A already includes scalar -1/2κ, not exponential +1
def ev(a,k):
 b=0
 for x in reversed(a):b=(b*k+int(x))%p
 return b
Kappa=[];YY=[];ZZ=[]
for k in range(4,p):
 qd=ev(Dq,k);ad=ev(Da,k)
 if not (qd and ad):continue
 q,a=inputrows(H,k); Kappa.append(k);YY.append(q*qd%p);ZZ.append((a+np.eye(5,dtype=np.int64))*ad%p)
 if len(Kappa)==82:break
def interp(Y,L):
 X=np.array([[pow(k,j,p) for j in range(L)] for k in Kappa[:L]],dtype=np.int64)
 return ((matinv(X)@np.array(Y[:L]).reshape(L,-1)).reshape((L,)+Y[0].shape)%p)
Qcoef=interp(YY,82);Acoef=interp(ZZ,12)
# change to global κ^e, e4=1; slots store (numerator,denominator)
e=[0,0,0,0,1]
def pad(a,e):return np.pad(a,(e,0))
A=[]
for i in range(5):
 row=[]
 for j in range(5):
  t=e[i]-e[j]; n=Acoef[:,i,j];d=Da
  if t>=0:n=pad(n,t)
  else:d=pad(d,-t)
  if i==j and e[i]:
   n=(pad(n,1)+np.pad(d,(0,len(n)+1-len(d)))*e[i])%p
   d=pad(d,1)
  row.append((n,d))
 A.append(row)
def translate(a,k):
 # ascending Taylor coefficients at ordinary integer k.
 b=np.zeros(len(a),dtype=np.int64)
 for i,c in enumerate(a):b[:i+1]=(b[:i+1]+int(c)*np.array([comb(i,j)*pow(k,i-j,p)%p for j in range(i+1)]))%p
 return b
def divseries(a,b,lo,hi):
 if not np.any(a):return {j:0 for j in range(lo,hi+1)}
 aa=np.flatnonzero(a)[0];bb=np.flatnonzero(b)[0];shift=aa-bb
 q=[]; bi=inv(b[bb])
 for j in range(max(0,hi-shift+1)):
  q.append(((int(a[aa+j]) if aa+j<len(a) else 0)-sum(int(b[bb+i])*q[j-i] for i in range(1,min(j+1,len(b)-bb))))*bi%p)
 return {j:q[j-shift] if j>=shift else 0 for j in range(lo,hi+1)}
def finite(pair,k,lo,hi):return divseries(translate(pair[0],k),translate(pair[1],k),lo,hi)
def infinite(pair,lo,hi):
 n,d=pair
 return divseries(np.pad(n[::-1],(len(d)-len(n),0)) if len(d)>=len(n) else n[::-1], np.pad(d[::-1],(len(n)-len(d),0)) if len(n)>=len(d) else d[::-1],lo,hi)
def amat(f):
 Z=[[f(A[i][j]) for j in range(5)] for i in range(5)]
 return {z:np.array([[Z[i][j][z] for j in range(5)] for i in range(5)],dtype=np.int64) for z in Z[0][0]}
roots=[0,1,2,3]
for d in D:
 a,b,c=map(int,d[::-1]);r=int(sy.sqrt_mod((b*b-4*a*c)%p,p));roots.extend([((-b+r)*inv(2*a))%p,((-b-r)*inv(2*a))%p])
assert len(set(roots))==10;print('roots',roots,flush=True)
Af=[amat(lambda f:finite(f,k,-1,12)) for k in roots]; Ai=amat(lambda f:infinite(f,0,3))
I=np.eye(5,dtype=np.int64)
def column(j):
 Q=[(Qcoef[:,j,i],pad(Dq,e[i])) for i in range(5)]
 Qf=[[finite(t,k,-13,-1) for t in Q] for k in roots]
 Qi=[infinite(t,-3,0) for t in Q]
 pf=[]
 for A,q in zip(Af,Qf):
  V={}
  for m in range(12,0,-1):
   r=(np.array([a[-m-1] for a in q])-sum((V[s]@A[s-m-1] for s in range(m+1,13)),start=np.zeros(5,dtype=np.int64)))%p
   V[m]=r@matinv((A[-1]-m*I)%p)%p
  pf.append(V)
 Pi={4:np.zeros(5,dtype=np.int64)}
 inv0=matinv(Ai[0])
 for m in range(3,-1,-1):
  r=(np.array([a[-m] for a in Qi])-(m+1)*Pi[m+1]-sum((Pi[s]@Ai[s-m] for s in range(m+1,4)),start=np.zeros(5,dtype=np.int64)))%p
  Pi[m]=r@inv0%p
 out=[]
 for i,(k,A,q) in enumerate(zip(roots,Af,Qf)):
  w0=sum((Pi[s]*pow(k,s,p) for s in range(4)),start=np.zeros(5,dtype=np.int64))%p
  for j,l in enumerate(roots):
   if i!=j:w0=(w0+sum((pf[j][m]*pow(inv(k-l),m,p) for m in range(1,13)),start=np.zeros(5,dtype=np.int64)))%p
  out.extend((np.array([a[-1] for a in q])-w0@A[-1]-sum((pf[i][m]@A[m-1] for m in range(1,13)),start=np.zeros(5,dtype=np.int64)))%p)
 return out
B=np.array([column(j) for j in range(12)],dtype=np.int64).T
for j in range(11):
 nz=np.flatnonzero(B[j:,j]);assert len(nz);v=j+nz[0];B[[v,j]]=B[[j,v]]
 B[j]=(B[j]*inv(B[j,j]))%p
 for i in range(j+1,len(B)):B[i]=(B[i]-B[i,j]*B[j])%p
assert np.all(B[11:,-1]==0)
z=np.zeros(11,dtype=np.int64)
for j in reversed(range(11)):z[j]=(B[j,-1]-B[j,j+1:11]@z[j+1:])%p
ans=[int(-v%p) for v in z]+[1]
print('50-coordinate matrix',B.shape,'rank',11,'E11',ans,flush=True)

```

For the modular rank of the κ0 constraint, retain the above through Af construction and append:
```python
# coefficient map from analytic primitive jets w0..w3 to q_-1..q_2 at κ=0.
T=np.zeros((20,20),dtype=np.int64)
A=Af[0]
for n0 in range(4):
 T[5*n0:5*n0+5,5*n0:5*n0+5]=(A[-1]+n0*I).T%p
 for i in range(n0):
  T[5*n0:5*n0+5,5*i:5*i+5]=A[n0-1-i].T
C=[]
for i in range(5):
 u=np.zeros(20,dtype=np.int64);u[i]=1;C.append(u)
for k,A in zip(roots[1:],Af[1:]):
 S=A[-1];u=next(row for row in S if np.any(row))%p
 C.append(np.concatenate([np.zeros(5,dtype=np.int64)]+[-u*pow(inv(k),j+1,p)%p for j in range(3)]))
def rank(B):
 B=B.copy();r=0
 for j in range(B.shape[1]):
  nz=np.flatnonzero(B[r:,j])
  if not len(nz):continue
  w=r+nz[0];B[[r,w]]=B[[w,r]]
  z=B[r]*inv(B[r,j])%p;B[r+1:]=(B[r+1:]-B[r+1:,j,None]*z)%p;r+=1
 return r
print('κ0 map rank',rank(T),'augmented',rank(np.column_stack((T,np.array(C).T)))), 
assert rank(T)==17 and rank(np.column_stack((T,np.array(C).T)))==20

```

For the generic resonance compatibility, run the bivariate CRT setup through the definition of reduce, then append:
```python
r=[reduce(-x**i*dt(f,kk)/2) for i in range(5)]
e=[0,0,0,0,1]
def lead(v):
 if not v:return [K.zero,K.zero]
 n=min(m[1] for m in v.numer.monoms());d=min(m[1] for m in v.denom.monoms())
 def z(F,j):return sum(c*hh**m[0] for m,c in F.items() if m[1]==j)
 a=z(v.numer,n);b=z(v.denom,d);assert n-d>=-1
 if n-d==-1:return [a/b,z(v.numer,n+1)/b-a*z(v.denom,d+1)/b**2]
 if n==d:return [K.zero,a/b]
 return [K.zero,K.zero]
L=[s.zeros(5),s.zeros(5)]
for i in range(5):
 for j in range(5):
  v=r[i][j]*kk**(e[i]-e[j])+((e[i]-K(1)/2)/kk+1 if i==j else 0)
  c=lead(v)
  for l in range(2):L[l][i,j]=c[l].as_expr()
M,S0=L
ell=(M+2*s.eye(5)).T.nullspace(); X=(M+3*s.eye(5)).nullspace()
print('dims',len(ell),len(X),flush=True)
print('compat',[(d.T*S0*u).applyfunc(s.cancel) for d in ell for u in X],flush=True)

```
