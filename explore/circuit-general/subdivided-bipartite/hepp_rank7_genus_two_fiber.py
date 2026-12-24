"""Undeformed degree-seven current-potential fiber: exact modular elliptic residual."""
from functools import lru_cache
from itertools import product,combinations
from random import Random
import sympy as S
from math import prod

fam=((0,1,2),(0,1,3),(0,2,3),(1,2,3))
base=((0,1),)+tuple((fam[j][i],4+j) for i in range(3) for j in range(4))
E=base+tuple(e for j in range(5) for e in ((j,9+j),(9+j,8)))+((5,8),(6,8))
V=range(14); n=12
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
D=tuple(range(1,13))+tuple(range(23,25))
for A in combinations(D,7):
 for b in product((0,1),repeat=5):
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
 K=(1,2,3,9,10,11,12,13); U=(4,5,6,7,8)
 q=S.diag(*[1/r for r in R])
 L=B*q*B.T
 phi=S.zeros(14,1)
 for i,v in zip(K,(1,4,9,S.Rational(2,5),S.Rational(13,7),S.Rational(16,5), S.Rational(34,7), S.Rational(83,11))):phi[i]=v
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
 As=[mul([[x*Jinv[e]*(int(s==a)-int(s==b))%p for e,((a,b),x) in enumerate(zip(E,r))] for r in cc],cct,p) for s in range(2,14)]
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
 assert Ev.rank()==5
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
  if len(pts)==33:break
 U=interp(dets[:6],p);F=interp(pts[:30],p)
 assert U[-1] and all(polyval(U,q,p)==y for q,y in dets)
 assert all(polyval(F,q,p)==y for q,y in pts)
 x=S.Symbol('x')
 poly=S.Poly.from_list(list(reversed(U)),x,modulus=p)
 assert poly.gcd(poly.diff()).degree()==0
 # d(G/U**(11/2)) numerator modulo p, 0<=deg G<=25.
 M=[[0]*26 for i in range(30)]
 for k in range(26):
  for t,a in enumerate(U):
   if k+t:M[k+t-1][k]=a*(k-11*two*t)%p
 r=lin(M,p,False)[0]
 R=lin([u+[v] for u,v in zip(M,F)],p,False)[0]
 print("seed prime quintic full residual rank",seed,p,U,r,R, "nonzero coefficients",sum(bool(x) for x in F),flush=True)
 assert (r,R)==(26,27)
run(8321,10007)
run(7261,10009)

def exact_quintic(seed):
 R,phi,j=point(seed)
 x=S.Symbol('x')
 dat=[]
 for q in range(6):
  ph=phi.copy();ph[8]=q
  diag=[(ph[a]-ph[b])/J for (a,b),J in zip(E,j)]
  dat.append((q,(C*S.diag(*diag)*C.T).det()))
 return S.Poly(S.interpolate(dat,x),x)
def abc(U,p):
 def mod(a): return int(a.p)*pow(int(a.q),-1,p)%p
 u=[mod(a) for a in reversed(U.all_coeffs())]
 x=U.gen; z=S.Symbol('z')
 F=S.Poly.from_list(list(reversed(u)),x,modulus=p)
 if F.degree()!=5 or F.gcd(F.diff()).degree():return
 def chi(a):return (0 if a==0 else 1 if pow(a,(p-1)//2,p)==1 else -1)
 d=next(a for a in range(2,p) if chi(a)==-1)
 n1=p+1+sum(chi(polyval(u,x,p)) for x in range(p))
 n2=p*p+1
 for t in range(p):
  for v in range(p):
   y,w=0,0
   for a in reversed(u):y,w=(y*t+d*w*v+a)%p,(y*v+w*t)%p
   n2+=chi((y*y-d*w*w)%p)
 T1=p+1-n1;T2=p*p+1-n2
 assert (T1*T1-T2)%2==0
 T3=(T1*T1-T2)//2
 poly=S.Poly(x**4-T1*x**3+T3*x*x-p*T1*x+p*p,x)
 if not poly.is_irreducible:return
 Q=S.Poly(S.resultant(poly.as_expr(),S.expand(z**4*poly.as_expr().subs(x,x/z)),x),z)
 factors=Q.factor_list()[1]
 roots=[f for f,m in factors if f.is_cyclotomic]
 if [f.as_expr() for f in roots]!=[z-1]:return
 return p,u,n1,n2,poly.as_expr(),[(g.degree(),m) for g,m in factors]
for seed in (8321,7261):
 U=exact_quintic(seed)
 for p in list(S.primerange(7,150)):
  try:
   rs=abc(U,p)
  except ValueError:continue
  if rs:
   print('absolute simplicity good reduction',seed,rs,flush=True)
   assert rs[:4] == ((13,[10,12,7,5,9,9],17,161) if seed==8321 else (11,[9,2,2,8,2,2],17,133))
   break
 else: raise Exception("no absolutely simple good reduction")
