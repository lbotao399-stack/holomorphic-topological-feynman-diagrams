"""Undeformed degree-five current-potential fiber: exact modular elliptic residual."""
from functools import lru_cache
from itertools import product,combinations
from random import Random
import sympy as S
from math import prod

fam=((0,1,2),(0,1,2),(0,2,3),(1,2,3))
base=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
E=base+tuple(e for j in range(3) for e in ((j,9+j),(9+j,8)))+((3,8),(6,8))
V=range(12); n=10
assert len(E)==2*n+1
perm={4:5,5:4}
idx={frozenset(e):i for i,e in enumerate(E)}
pedge=[idx[frozenset(perm.get(v,v) for v in e)] for e in E]
assert pedge[0]==0 and sum(a!=b for a,b in enumerate(pedge))==6
assert sum(pedge[i]>pedge[j] for i in range(len(E)) for j in range(i+1,len(E)))%2==1
assert all(perm.get(v,v)==v for v in (0,1,2,3,8,9,10,11))
for mask in range(1<<len(V)):
 k=mask.bit_count()
 if k>=2:
  assert sum((mask>>a&1) and (mask>>b&1) for a,b in E)<=2*k-3
B=S.Matrix([[int(k==a)-int(k==b) for a,b in E] for k in V if k])
def tree(ids):
 p=list(V)
 def f(a):
  while p[a]!=a:a=p[a]
  return a
 for i in ids:
  a,b=E[i];a,b=f(a),f(b)
  if a==b:return False
  p[a]=b
 return True
sp=[]
for e in range(len(E)):
 if tree((*sp,e)):sp.append(e)
Bi=B[:,sp].inv()
C=[]
for e in range(len(E)):
 if e not in sp:
  a=[0]*len(E);a[e]=1
  for j,v in zip(sp,-Bi*B[:,e]):a[j]=int(v)
  C.append(a)
C=S.Matrix(C)
def detint(M):
 a=[list(map(int,r)) for r in M.tolist()];den=1;sgn=1;n=len(a)
 for i in range(n-1):
  j=next((j for j in range(i,n) if a[j][i]),None)
  if j is None:return 0
  if j!=i:a[i],a[j]=a[j],a[i];sgn=-sgn
  x=a[i][i]
  for j in range(i+1,n):
   for k in range(i+1,n):a[j][k]=(x*a[j][k]-a[j][i]*a[i][k])//den
   a[j][i]=0
  den=x
 return sgn*a[-1][-1]
tops=[]
D=tuple(range(1,13))+tuple(range(19,21))
for A in combinations(D,7):
 for b in product((0,1),repeat=3):
  T=tuple(sorted((*A,*(13+2*i+j for i,j in enumerate(b)))))
  F=tuple(j for j in range(1,len(E)) if j not in T)
  if not tree((0,*T)) or not tree((0,*F)):continue
  sgn=detint(C[:,T])*detint(B[1:,T])
  assert abs(sgn)==1
  tops.append((T,sgn))
assert tops
print("Laman checked and signed forest terms",len(tops),flush=True)
def point(seed):
 rng=Random(seed)
 R=[S.Integer(1)]+[S.Integer(rng.randint(1,5)) for i in E[1:]]
 K=(1,2,3,9,10,11); U=(4,5,6,7,8)
 q=S.diag(*[1/r for r in R])
 L=B*q*B.T
 phi=S.zeros(12,1)
 for i,v in zip(K,(1,4,9,S.Rational(2,5),S.Rational(13,7),S.Rational(16,5))):phi[i]=v
 vv=L.extract([i-1 for i in U],[i-1 for i in U]).inv()*L.extract([i-1 for i in U],[i-1 for i in K])*phi.extract(K,[0])
 for i,v in zip(U,-vv):phi[i]=v
 j=q*B.T*phi[1:,:]
 lam=B*j
 assert all(j) and all(lam[i-1]==0 for i in U) and all(lam[i-1]!=0 for i in K)
 return R,phi,j
def lin(A,p,with_id=True):
 n=len(A);m=len(A[0]); A=[list(row)+([int(i==j) for j in range(n)] if with_id else []) for i,row in enumerate(A)]
 r=0;D=1
 for i in range(m):
  j=next((j for j in range(r,n) if A[j][i]%p),None)
  if j is None:continue
  if j!=r:A[r],A[j]=A[j],A[r];D=-D
  z=A[r][i]%p;D=D*z%p;zi=pow(z,-1,p)
  A[r]=[v*zi%p for v in A[r]]
  for j in range(n):
   if j!=r and A[j][i]%p:
    f=A[j][i];A[j]=[(v-f*w)%p for v,w in zip(A[j],A[r])]
  r+=1
  if r==n:break
 return r,D%p,[row[m:] for row in A]
def mul(A,B,p):
 return [[sum(x*y for x,y in zip(r,c))%p for c in zip(*B)] for r in A]
def polyval(A,q,p):
 r=0
 for a in reversed(A):r=(r*q+a)%p
 return r
def interp(T,p):
 P=[0]*len(T);F=[1]
 for x,y in T:
  f=(y-polyval(P,x,p))*pow(polyval(F,x,p),-1,p)%p
  for i,c in enumerate(F):P[i]=(P[i]+f*c)%p
  F=[(-x*F[0])%p]+[(F[i-1]-x*F[i])%p for i in range(1,len(F))]+[F[-1]]
 return P
def direct_pf(cc,cct,inv,Jinv,p):
 def T(A):return [list(v) for v in zip(*A)]
 As=[mul([[x*Jinv[e]*(int(s==a)-int(s==b))%p for e,((a,b),x) in enumerate(zip(E,r))] for r in cc],cct,p) for s in range(2,12)]
 Bs=[mul(A,inv,p) for A in As]
 two=pow(2,-1,p)
 forms={(i,j):{} for i,j in combinations(range(n),2)}
 for a,b in combinations(range(n),2):
  X=mul(Bs[a],As[b],p)
  for i,j in forms:
   forms[i,j][(1<<a)|(1<<b)]=(X[j][i]-X[i][j])*two%p
 @lru_cache(None)
 def wedgesign(k,l):
  if k&l:return 0
  v=sum((l&((1<<i)-1)).bit_count() for i in range(n) if k>>i&1)
  return (-1)**v
 @lru_cache(None)
 def pf(J):
  if not J:return {0:1}
  F={}
  for st,j in enumerate(J[1:],1):
   for k,a in forms[J[0],j].items():
    for l,b in pf((*J[1:st],*J[st+1:])).items():
     sgn=wedgesign(k,l)
     if sgn:F[k|l]=(F.get(k|l,0)+(-1)**(st+1)*sgn*a*b)%p
  return F
 return pf(tuple(range(n))).get((1<<n)-1,0)
def run(seed,p):
 R,phi,j=point(seed)
 def modular(a):
  a=S.Rational(a);return int(a.p)*pow(int(a.q),-1,p)%p
 Jinv=list(map(lambda a:modular(1/a),j))
 P=list(map(modular,phi))
 d=[int(a==8)-int(b==8) for a,b in E]
 # The intercept is defined independently by setting phi_8 to zero.
 t0=[((0 if a==8 else P[a])-(0 if b==8 else P[b]))*Jinv[e]%p for e,(a,b) in enumerate(E)]
 Dq=S.diag(*[S.Rational(d_i)/J for d_i,J in zip(d,j)])
 Ev=C*Dq*C.T
 assert Ev.rank()==3
 cc=[[int(q)%p for q in r] for r in C.tolist()]
 cct=[list(q) for q in zip(*cc)]
 pts=[]; dets=[];two=pow(2,-1,p)
 for q in range(1,p):
  t=[(v+d_i*J_i*q)%p for v,d_i,J_i in zip(t0,d,Jinv)]
  M=mul([[x*v%p for x,v in zip(r,t)] for r in cc],cct,p)
  rk,det,inv=lin(M,p)
  if rk<n:continue
  K=mul(mul(cct,inv,p),cc,p)
  K=[[(-two*x)%p for x in r] for r in K]
  @lru_cache(None)
  def wick(A):
   if not A:return 1
   e=A[0]
   return sum(K[e][f]*wick((*A[1:k],*A[k+1:])) for k,f in enumerate(A[1:],1))%p
  y=sum(sgn*wick(A)*prod(Jinv[e] for e in A) for A,sgn in tops)%p
  if len(pts)<2:assert y==direct_pf(cc,cct,inv,Jinv,p),(q,y,direct_pf(cc,cct,inv,Jinv,p))
  pts.append((q,y*pow(det,n//2,p)%p))
  dets.append((q,det))
  if len(pts)==18:break
 U=interp(dets[:4],p);F=interp(pts[:15],p)
 assert U[-1] and all(polyval(U,q,p)==y for q,y in dets)
 assert all(polyval(F,q,p)==y for q,y in pts)
 x=S.Symbol('x')
 poly=S.Poly.from_list(list(reversed(U)),x,modulus=p)
 assert poly.gcd(poly.diff()).degree()==0
 # d(G/U**(9/2)) numerator modulo p, 0<=deg G<=12.
 M=[[0]*13 for i in range(15)]
 for k in range(13):
  for t,a in enumerate(U):
   if k+t:M[k+t-1][k]=a*(k-9*two*t)%p
 r=lin(M,p,False)[0]
 R=lin([u+[v] for u,v in zip(M,F)],p,False)[0]
 print("seed prime cubic full residual rank",seed,p,U,r,R, "nonzero coefficients",sum(bool(x) for x in F),flush=True)
 assert (r,R)==(13,14)

from fractions import Fraction as Fr
from math import isqrt,lcm
def exact_data(seed):
 R,phi,j=point(seed)
 q=S.Symbol("q")
 qDegree=3*(n//2)-1
 rows=[]; js=[1/z for z in j]
 denj=lcm(*(int(z.q) for z in js)); jj=[int(z*denj) for z in js]
 mJ=[(A,sgn*prod(jj[e] for e in A)) for A,sgn in tops]
 for q0 in range(qDegree+10):
  pp=phi.copy();pp[8]=q0
  t=[(pp[a]-pp[b])/J for (a,b),J in zip(E,j)]
  M=C*S.diag(*t)*C.T
  z=M.det()
  if not z:continue
  K=-z*C.T*M.inv()*C/2
  de=lcm(*(int(K[e,f].q) for e in range(len(E)) for f in range(e+1,len(E))))
  cov=[[int(K[e,f]*de) for f in range(len(E))] for e in range(len(E))]
  @lru_cache(None)
  def wk(A):
   if not A:return 1
   return sum(cov[A[0]][b]*wk((*A[1:k],*A[k+1:])) for k,b in enumerate(A[1:],1))
  u=sum(sig*wk(A) for A,sig in mJ)
  f=S.Rational(u,de**(n//2)*denj**n)
  rows.append((q0,z,f))
  if len(rows)==qDegree+4:break
 assert len(rows)==qDegree+4
 U=S.Poly(S.interpolate([(a,b) for a,b,c in rows[:4]],q),q)
 P=S.Poly(S.interpolate([(a,c) for a,b,c in rows[:qDegree+1]],q),q)
 assert all(U.eval(a)==b and P.eval(a)==c for a,b,c in rows)
 star=[b if a==8 else a for a,b in E if 8 in (a,b)]
 lo=max(phi[v] for v in star if phi[v]<phi[8]); hi=min(phi[v] for v in star if phi[v]>phi[8])
 assert U.count_roots(lo,hi)==0 and U.eval(phi[8])>0
 print('exact physical interval',seed,lo,hi,flush=True)
 return q,U,P,lo,hi
def rr(poly):
 return [Fr(int(v.p),int(v.q)) for v in poly.all_coeffs()]
def bounds(coeff,lo,hi):
 a=b=coeff[0]
 for c in coeff[1:]:
  p=(a*lo,a*hi,b*lo,b*hi);a,b=min(p)+c,max(p)+c
 return a,b
def enclosure(m,U,P):
 grid=10**56;sqrt_grid=10**36
 l=h=0
 for i in range(m):
  a=Fr(i,m);b=Fr(i+1,m)
  u,v=bounds(U,a,b);r,s=bounds(P,a,b)
  if u<=0:return None
  su=isqrt((u.numerator*sqrt_grid**2)//u.denominator)
  sv=isqrt((v.numerator*sqrt_grid**2)//v.denominator)+1
  if not su:return None
  d0=u**(n//2)*Fr(su,sqrt_grid);d1=v**(n//2)*Fr(sv,sqrt_grid)
  g=(r/d0,r/d1,s/d0,s/d1)
  l+=int(min(g)*grid//1);h-=int(-max(g)*grid//1)
 return Fr(l,m*grid),Fr(h,m*grid)
for seed in (8321,7261):
 q,U,P,a,b=exact_data(seed)
 PU=rr(S.Poly(U.as_expr().subs(q,a+(b-a)*q),q))
 PN=rr(S.Poly((b-a)*P.as_expr().subs(q,a+(b-a)*q),q))
 for m in (1024,4096,16384,65536):
  result=enclosure(m,PU,PN)
  if result is None:continue
  l,h=result
  print('rigorous rational enclosure',seed,m,l,h,float(l),float(h),flush=True)
  if not l<=0<=h:break
 else:raise ValueError('did not separate from zero')
