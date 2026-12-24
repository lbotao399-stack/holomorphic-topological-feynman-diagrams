from functools import lru_cache
from itertools import product,combinations
from random import Random
import sympy as S
from math import prod
import sys
degree=int(sys.argv[1]) if len(sys.argv)>1 else 7
assert degree in (5,7,9,11)
leaf=degree
r=degree-2

E=tuple((i,i+1) for i in range(degree-1))+tuple((i,leaf) for i in range(degree))
V=range(degree+1); n=degree-1
assert len(E)==2*n+1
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
D=tuple(range(1,len(E)))
for T in combinations(D,n):
 F=tuple(j for j in D if j not in T)
 if not tree((0,*T)) or not tree((0,*F)):continue
 sign=detint(C[:,T])*detint(B[1:,T])
 assert abs(sign)==1
 tops.append((T,sign))
assert tops
print("Laman checked and signed forest terms",len(tops),flush=True)
def point(seed):
 rng=Random(seed)
 R=[S.Integer(1)]+[S.Integer(rng.randint(1,5)) for i in E[1:]]
 phi=S.Matrix([i*i for i in range(degree)]+[0])
 spoke=range(degree-1,len(E))
 phi[leaf]=sum(phi[E[e][0]]/R[e] for e in spoke)/sum(1/R[e] for e in spoke)
 j=S.diag(*[1/z for z in R])*B.T*phi[1:,:]
 lam=B*j
 assert all(j) and lam[leaf-1]==0 and all(lam[i-1]!=0 for i in range(1,leaf))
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
 As=[mul([[x*Jinv[e]*(int(s==a)-int(s==b))%p for e,((a,b),x) in enumerate(zip(E,r))] for r in cc],cct,p) for s in range(2,len(V))]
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
 d=[int(a==leaf)-int(b==leaf) for a,b in E]
 # The intercept is defined independently by setting phi_8 to zero.
 t0=[((0 if a==leaf else P[a])-(0 if b==leaf else P[b]))*Jinv[e]%p for e,(a,b) in enumerate(E)]
 Dq=S.diag(*[S.Rational(d_i)/J for d_i,J in zip(d,j)])
 Ev=C*Dq*C.T
 assert Ev.rank()==r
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
  if len(pts)<1:assert y==direct_pf(cc,cct,inv,Jinv,p),(q,y,direct_pf(cc,cct,inv,Jinv,p))
  pts.append((q,y*pow(det,n//2,p)%p))
  dets.append((q,det))
  if len(pts)==(n//2)*r+3:break
 U=interp(dets[:r+1],p);F=interp(pts[:(n//2)*r],p)
 assert U[-1] and all(polyval(U,q,p)==y for q,y in dets)
 assert all(polyval(F,q,p)==y for q,y in pts)
 x=S.Symbol('x')
 poly=S.Poly.from_list(list(reversed(U)),x,modulus=p)
 assert poly.gcd(poly.diff()).degree()==0
 # d(G/U**(9/2)) numerator modulo p, 0<=deg G<=12.
 cols=(n//2-1)*r+1
 M=[[0]*cols for i in F]
 for k in range(cols):
  for t,a in enumerate(U):
   if k+t:M[k+t-1][k]=a*(k-(n-1)*two*t)%p
 base_rank=lin(M,p,False)[0]
 R=lin([u+[v] for u,v in zip(M,F)],p,False)[0]
 print("seed prime cubic full residual rank",seed,p,U,base_rank,R, "nonzero coefficients",sum(bool(x) for x in F),flush=True)
 assert (base_rank,R)==(cols,cols+1)

assert degree==5
R,phi,j=point(8321)
rows=[]
for q0 in range(12):
 pp=phi.copy();pp[leaf]=q0
 t=[(pp[a]-pp[b])/J for (a,b),J in zip(E,j)]
 M=C*S.diag(*t)*C.T
 Uq=M.det()
 if not Uq:continue
 K=-C.T*M.inv()*C/2
 @lru_cache(None)
 def wk(A):
  if not A:return 1
  return sum(K[A[0],b]*wk((*A[1:k],*A[k+1:])) for k,b in enumerate(A[1:],1))
 z=Uq**(n//2)*sum(sig*wk(A)*prod(1/j[e] for e in A) for A,sig in tops)
 rows.append((q0,Uq,z))
 if len(rows)==9:break
q=S.Symbol('q');U=S.Poly(S.interpolate([(a,b) for a,b,c in rows[:4]],q),q)
P=S.Poly(S.interpolate([(a,c) for a,b,c in rows[:6]],q),q)
assert all(U.eval(a)==b and P.eval(a)==c for a,b,c in rows)
print("exact determinant",U.as_expr(),flush=True)
print("exact density numerator",P.as_expr(),flush=True)
from fractions import Fraction as Fr
from math import isqrt
def fconvert(poly):return [Fr(int(v.p),int(v.q)) for v in poly.all_coeffs()]
def bounds(coeff,lo,hi):
 a=b=coeff[0]
 for c in coeff[1:]:
  p=(a*lo,a*hi,b*lo,b*hi)
  a,b=min(p)+c,max(p)+c
 return a,b
def enclosure(m,Pu,Nu):
 grid=10**15;sqrt_grid=10**13
 l=h=0
 for i in range(m):
  a=Fr(m+3*i,m);b=Fr(m+3*(i+1),m)
  u,v=bounds(Pu,a,b);r,s=bounds(Nu,a,b)
  assert u>0
  su=isqrt((u.numerator*sqrt_grid**2)//u.denominator)
  sv=isqrt((v.numerator*sqrt_grid**2)//v.denominator)+1
  d0=u*u*Fr(su,sqrt_grid);d1=v*v*Fr(sv,sqrt_grid)
  g=(r/d0,r/d1,s/d0,s/d1)
  l+=int(min(g)*grid//1)
  h-=int(-max(g)*grid//1)
 return Fr(3*l,m*grid),Fr(3*h,m*grid)
uv=fconvert(U);pv=fconvert(P)
for m in (1024,4096,16384,65536):
 lo,hi=enclosure(m,uv,pv)
 print('rigorous physical q integral enclosure',m,float(lo),float(hi),str(lo),str(hi),flush=True)
 if hi<0:break
assert hi<0 and m==1024
assert (lo,hi)==(Fr(-734256240219,25600000000000000),Fr(-5414585336013,204800000000000000))
G=[]
for k in range(n//2,0,-1):
 A=S.rem(-P*S.invert(U.diff()*(S.Integer(k)-S.Rational(1,2)),U),U)
 G.append(A)
 P=S.exquo(P-(U*A.diff()-(S.Integer(k)-S.Rational(1,2))*U.diff()*A),U)
assert not P.is_zero and P.degree()==1
roots=U.intervals(eps=S.Rational(1,10**6))
zero=-P.nth(0)/P.nth(1)
print("final de Rham degree/zero",P.as_expr(),zero,float(zero),"intervals",roots, "base q0", phi[leaf],flush=True)
for k,((a,b),m) in enumerate(roots[:-1]):
 c,d=roots[k+1][0]
 mid=(b+c)/2
 assert U.eval(mid)
 if U.eval(mid)>0 and not a<=zero<=d:
  print('positive real oval with fixed sign integrand',k,float(a),float(d),S.sign(P.eval(mid)),flush=True)
  break
else:
 raise AssertionError('expected a positive real oval')
