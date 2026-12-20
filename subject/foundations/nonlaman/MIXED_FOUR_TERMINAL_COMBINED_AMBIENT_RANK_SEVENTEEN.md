# The pinned split cut row has exact rank seventeen: no ambient sector-overlap upper

This is a **row-module** obstruction to lowering the common cut upper by finding overlap between the full algebraic and exponential reductions. It does not prove that any one physical contour detects all 17 directions, nor does it prove minimal order 17 or 18 for the physical cut or uncut function. The exact established physical lower remains a separate monodromy/action result.

For d=(1,2,3), one active z source beta=1, the algebraic exact row lives in the rank-six compact exterior-square genus-two system. The exponential row lives in the rank-eleven middle-extension system proved earlier. The common total row is their direct sum with nonzero constant sector scalings; its cyclic dimension is at most 17. At h=16,p=65521, append to the 17 outer exponential Krylov columns the six rows of algebraic cohomology coordinates for the corresponding 17 differentiated algebraic row entries. Both use the derivative in h; multiplying either sector by a nonzero overall constant has no effect on the test. The exact primitive block is zero in these new six rows. The bounded exponential exact block has 1148 columns, all independent, and the augmented finite field matrix has rank 1165, without any drop among the first 17 Krylov columns.

## Why the larger modular search is exhaustive

Use the previous exact h=16 matrix T_0 inverse with common denominator Delta of degree 21, factor kappa^9*product(kappa-d_i)^2*product(D_i). At fixed h=16 the H-jet depth needed here is 18 (16 Krylov differentiations plus two already in the jump). The prior adjugate recurrence bounds therefore give a common exponential row denominator kappa*Delta^18 and infinity degree <=3+36*18=651. Thus rational numerators each have degree <=1030. In the modular test use Dq=(kappa*D1*D2*D3)^20, degree 140. The 119 component functions Dq times these differentiated rows are confirmed to be polynomials of degree <=162: construct the first 163-point interpolant, then validate at 1350 distinct ordinary kappa nodes. After clearing the coarse denominator the identity error degree is at most 1170, so this is an exact polynomial identity, not a degree fit. In particular modular infinity degree <=22 and no poles at kappa=d_i. The analyzed exact QQ gauges at h=16 still apply, including the kappa^1 on the x^4 basis near zero and kappa^-1 on the last two rows at infinity. The same residue eigenvalues and good-prime reduction give the finite primitive bounds: any exact characteristic-zero primitive has origin raw pole <=163 before reduction and smaller along all remaining finite factors; no chance of a spurious mod-p resonance before 32760. After reduction the verified sharper q bounds force primitives to have denominator Dq and raw infinity degree <=23, exactly the box employed (7×164=1148 columns). The separate six algebraic row coordinates are exact rational h-jet evaluations with good denominators mod p. A characteristic-zero generic relation would specialize to h=16 and reduce mod p after normalizing the scalar relation coefficients; a putative pole in the primitive under either normalization is excluded by injectivity of the exponential twist at infinity, as in the earlier rank-eleven proof. This contradicts the modular 17-column independence. It follows that the **ambient split total row has exact cyclic dimension 17** over Q(h), and after extension to C(h).

## Reproduction: algebraic column block

```python
import sympy as s
from itertools import combinations
from functools import lru_cache
x,y,h=s.symbols('x y h'); K=s.QQ.frac_field(h); hh=K.gens[0]
PP=lambda q:s.Poly(q,x,domain=K)
d=(1,2,3); A=PP((x-d[0])*(x-d[1])); P=PP(s.prod(x-ai for ai in d)); D=PP(x*x-h); f=P*D
ld=s.invert(P*D.diff(),D)
@lru_cache(None)
def reduce(N,m):
 for j in range(m,0,-1):
  V=((N*ld).rem(D)).mul_ground(1/(s.Rational(1,2)-j))
  N=(N-((V.diff()*D+(V*D.diff()).mul_ground(s.Rational(1,2)-j))*P+(V*D*P.diff()).mul_ground(s.Rational(1,2)))).exquo(D)
 while N.degree()>3:
  B=PP(x**(N.degree()-4)); r=B.diff()*f+(B*f.diff()).mul_ground(s.Rational(1,2))
  N-=r.mul_ground(N.LC()/r.LC())
 return [K.from_sympy(N.nth(j)) for j in range(4)]
G=[reduce(PP(x**j/2),1) for j in range(4)]
pairs=list(combinations(range(4),2)); S=[[K.zero]*6 for i in range(6)]
for a,(i,j) in enumerate(pairs):
 for c in range(4):
  for l,r,v in [(c,j,G[i][c]),(i,c,G[j][c])]:
   if l!=r:S[a][pairs.index(tuple(sorted((l,r))))]+=v if l<r else -v
e1=sum(d);e2=sum(i*j for i,j in combinations(d,2));e3=s.prod(d)
T=(h+e2)*(x*y+h)-(h*e1+e3)*(x+y)
U=(h*e1+e3)*(x*y+h)-(h*h+h*e2)*(x+y)
dd=s.prod(h-ai**2 for ai in d)
Scl=-(h-d[0]**2)*(h-d[1]**2)*(h-d[2]**2)**2/(
 s.prod(d[0]-ai for ai in d[1:])*s.prod(d[1]-d[i] for i in [0,2]))
rows=[K.zero]*6
rv=lambda i,m:reduce(PP(x**i)*A,m)
for m,F in [(3,5*h*U*T*T/dd**2),(2,-U/dd-2*h*U*T/dd**2),(1,-h*U/(3*dd**2))]:
 for (a,b),coef in s.Poly(F,x,y).terms():
  va=rv(a,m);vb=rv(b+1,m)
  vc=rv(a+1,m);vd=rv(b,m)
  fac=K.from_sympy(s.cancel(Scl*coef))
  for i,(c,e) in enumerate(pairs):
   rows[i]+=fac*(va[c]*vb[e]-vc[c]*vd[e])
 print('assembled denominator order',m,flush=True)
print('row at h=16', [v.as_expr().subs(h,16) for v in rows],flush=True)
import numpy as np
from math import comb
p=65521; h0=16; N=17
def cmod(x):return int(x.p)*pow(int(x.q)%p,-1,p)%p
def conv(a,b):
 return np.convolve(a,b)[:N]%p
def jet(v):
 nu,de=s.fraction(v.as_expr())
 def pol(q):
  ret=np.zeros(N,dtype=np.int64)
  for (n,),c in s.Poly(q,h).terms():
   cc=cmod(c)
   for j in range(min(N,n+1)):
    ret[j]+=cc*comb(n,j)*pow(h0,n-j,p)%p
  return ret%p
 u,d=map(pol,(nu,de))
 r=np.zeros(N,dtype=np.int64);di=pow(int(d[0]),-1,p)
 for j in range(N):
  r[j]=(u[j]-d[1:j+1]@r[j-1::-1] if j else u[0])*di%p
 return r
a=np.array([jet(v) for v in rows]).T
B=np.array([[jet(v) for v in row] for row in S]).transpose((2,0,1))
ans=[a[0]]
for j in range(16):
 m=len(a)-1
 a=np.array([(i+1)*a[i+1]+sum(a[k]@B[i-k] for k in range(i+1)) for i in range(m)])%p
 ans.append(a[0])
print('ALGROW',np.array(ans,dtype=np.int64).tolist(),flush=True)
```

## Reproduction: augmented exact-block rank

```python
import numpy as np
p=65521; H=16; n=19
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
def col(c):return np.pad(c,(0,15-len(c)))
half=inv(2)
def data(h,k):
 ss=np.array([-1,0,h]); s2=mul(ss,ss); sp=dx(ss)
 g=[np.array([k-b-c,h+b*c,-k*h])%p for b,c in ((2,3),(1,3),(1,2))]
 f=mul(g[0],mul(g[1],g[2])); fp=dx(f)
 def fd(z):
  r=np.zeros(7,dtype=np.int64)
  for i in range(3):
   r=add(r,mul(z,mul(g[(i+1)%3],g[(i+2)%3])))
  return r
 def uv(j):
  v=mon(j)
  return col(mul(add(mul(dx(v),f),-half*mul(v,fp)),s2))
 def vv(j):
  v=mon(j)
  return col(mul(f,add(mul(add(mul(dx(v),f),half*mul(v,fp)),ss),-mul(mul(v,f),sp))))
 T=np.array([uv(j) for j in range(6)]+[vv(j) for j in range(2)]+[col(mul(f,mul(s2,mon(j)))) for j in range(5)]+[col(mul(f,mul(ss,mon(j)))) for j in range(2)]).T
 def right(ft,kflag):
  res=[]
  for j in range(7):
   m=mon(j if j<5 else j-5); b=mul(m,s2 if j<5 else ss)
   # With h derivative, B_t-2(B/S)S_t vanishes for ordinary rows and is -x^2*m for puncture rows.
   t=mul(f,-mul(mon(2),m)) if not kflag and j>=5 else np.zeros(1,dtype=np.int64)
   res.append(col(add(t,-half*mul(b,ft))))
  return np.array(res).T
 return T,right(fd(np.array([0,1,-k])%p),False),right(fd(np.array([1,0,-h])%p),True)
def jet(h,k):
 arr=[data(h+i,k)[:2] for i in range(8)]
 Ti=np.array([a[0] for a in arr]); Ni=np.array([a[1] for a in arr]); 
 ts=(VI@Ti.reshape(8,-1)).reshape(Ti.shape)%p
 ns=(VI@Ni.reshape(8,-1)).reshape(Ni.shape)%p
 X=[]; M=matinv(ts[0])
 for i in range(n):
  r=ns[i].copy() if i<8 else np.zeros_like(ns[0])
  for j in range(1,min(i+1,8)):r=(r-ts[j]@X[i-j])%p
  X.append((M@r)%p)
 Ak=(M@data(h,k)[2])[8:,:].T%p; Ak=(Ak-half*inv(k)*np.eye(7,dtype=np.int64))%p
 return np.asarray(X)[:,8:,:].transpose((0,2,1)),Ak
VI=matinv(np.array([[pow(i,j,p) for j in range(8)] for i in range(8)],dtype=np.int64))
def product(X,Y,N):
 return np.array([sum((X[j]@Y[i-j] for j in range(i+1)), start=np.zeros(X.shape[1:-1]+Y.shape[2:],dtype=np.int64))%p for i in range(N)])
def sc(p0,p1,P):
 R=(p0*P.copy())%p
 R[1:] = (R[1:]+p1*P[:-1])%p
 return R
def inputrows(h,k):
 B,A=jet(h,k)
 # raw g1*g2 including sign.
 G1=np.array([k-5,h+6,-h*k]);G2=np.array([k-4,h+3,-h*k]);Gd=np.array([0,1,-k])
 Q=np.zeros((n,5),dtype=np.int64)
 Q[:3]=np.array([-mul(G1,G2),-add(mul(Gd,G2),mul(G1,Gd)),-mul(Gd,Gd)])%p
 u=np.array([pow(-1,i,p)*pow(inv(h),i+1,p)%p for i in range(n)])
 def cv(a,b):return np.convolve(a,b)[:n]%p
 R=np.zeros((n,7),dtype=np.int64)
 R[:,2]=cv(Q[:,4],u); R[:,1]=cv(Q[:,3],u);R[:,0]=(cv(Q[:,2],u)+cv(R[:,2],u))%p
 R[:,5]=(Q[:,0]+R[:,0])%p;R[:,6]=(Q[:,1]+R[:,1])%p
 c=np.zeros((n,7),dtype=np.int64); c[:,:5]=(k*Q)%p
 def hd(c):
  m=len(c)-1
  return (c[1:]*np.arange(1,m+1)[:,None]+product(c,B,m))%p
 c1=hd(c);c2=hd(c1)
 r=(c[:-2]+4*sc(h,1,c1[:-1])+4*inv(3)*sc(h,1,sc(h,1,c2))-inv(3)*(2-inv(k))*sc(h,1,R[:-2]))%p
 rows=[r[0]]
 for i in range(16):
  r=hd(r)
  rows.append(r[0])
 return np.array(rows), A
Ddeg=7*20
m=Ddeg+24
S=[]
for k in range(1,p):
 d=[k,(H+6)**2+4*H*k*(k-5),(H+3)**2+4*H*k*(k-4),(H+2)**2+4*H*k*(k-3)]
 if k in [1,2,3] or any(t%p==0 for t in d):continue
 q,A=inputrows(H,k)
 logd=20*(inv(k)+sum((4*H*(2*k-s))*inv(t) for s,t in zip([5,4,3],d[1:])))%p
 dd=pow(int(np.prod([a%p for a in d],dtype=np.int64))%p,16,p)
 # Avoid fixed-width overflow in the product of four residues.
 dd=pow((d[0]*d[1]*d[2]*d[3])%p,20,p)
 w=np.array([pow(k,j,p) for j in range(m)],dtype=np.int64)
 z=(np.arange(m)*inv(k)-logd)%p
 U=(np.eye(7,dtype=np.int64)[:,:,None]*z+A.T[:,:,None]+np.eye(7,dtype=np.int64)[:,:,None])%p
 E=(U*w*inv(dd))%p
 S.append(np.hstack((E.reshape(7,-1),q.T)))
 if len(S)==m+9:break
print('sampled',len(S),'points',flush=True)
Alg=np.array([[55750,21021,35047,1388,62552,48117],[47597,10553,7739,48865,56506,61654],[57916,50601,19870,10285,33740,12495],[17087,1113,62217,58000,41000,44086],[15852,31506,42751,53330,25487,38653],[3936,57642,35504,13942,51639,21513],[34579,13922,7636,56702,20258,57940],[52171,9283,25596,24692,35432,146],[35245,12068,51684,55704,42850,15553],[27523,60737,63665,14498,10006,8593],[54497,53453,49026,11302,18355,41083],[7501,42324,41262,1697,64865,51444],[3797,27202,20066,33007,51872,27046],[45411,64776,7652,18978,56630,27042],[18427,37473,2204,57778,56184,14429],[25738,21642,19876,42412,47127,854],[40239,11077,25047,12869,22663,64649]],dtype=np.int64).T
B=np.vstack(S+[np.hstack((np.zeros((6,7*m),dtype=np.int64),Alg))]);rank=0;drops=[]
for j in range(B.shape[1]):
 nz=np.flatnonzero(B[rank:,j])
 if not len(nz): drops.append(j);continue
 v=rank+nz[0]; B[[v,rank],j:]=B[[rank,v],j:]
 b=B[rank,j:]*inv(B[rank,j])%p
 B[rank+1:,j:]=(B[rank+1:,j:]-B[rank+1:,j,None]*b)%p
 rank+=1
 if j%100==0:print('pivot',j,rank,flush=True)
print('rank',rank,'exact-block',7*m,'drops',drops,flush=True)

```

## Reproduction: prove the modular pole profile

Keep the same modular connection and inputrows code through the end of its function definition, then append:

```python
def Dq(k):
 return pow(k*((H+6)**2+4*H*k*(k-5))*((H+3)**2+4*H*k*(k-4))*((H+2)**2+4*H*k*(k-3))%p,20,p)
ks=[]; values=[]; weights=None; K=None; Y=None
for k in range(4,p):
 dd=Dq(k)
 if dd==0:continue
 y=inputrows(H,k)[0].ravel()*dd%p
 if len(ks)<163:
  ks.append(k);values.append(y)
  if len(ks)==163:
   K=np.asarray(ks);Y=np.asarray(values)
   weights=[]
   for a in K:
    w=1
    for b in K:
     if a!=b:w=w*int(a-b)%p
    weights.append(inv(w))
   weights=np.asarray(weights,dtype=np.int64)
 else:
  u=np.array([inv(k-b) for b in K],dtype=np.int64)*weights%p
  assert np.array_equal((u@Y)*inv(u.sum())%p,y),(k,y[:7])
  ks.append(k)
 if len(ks)%200==0:print('validated',len(ks),flush=True)
 if len(ks)==1350:break
assert Y.shape==(163,119) and len(ks)==1350
print('verified all 119 numerator values, 1350 nodes',flush=True)

```

Independent cold replays regenerated the exact algebraic h-jet coordinates, obtained rank 1165 with zero Krylov drops after the 1148-column exact block, and matched all 119 pole-profile components at 1350 nodes. This row result is independent of the [physical ordinary monodromy dimensions](MIXED_FOUR_TERMINAL_PHYSICAL_MONODROMY_EXACT_SIX_SEVEN.md) and [physical order-ten lower bound](MIXED_FOUR_TERMINAL_FOUR_ANALYTIC_ORDER_TEN.md).
