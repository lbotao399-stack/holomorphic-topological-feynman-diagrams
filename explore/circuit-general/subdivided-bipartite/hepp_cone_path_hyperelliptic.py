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
 # Coefficient map of G/U**((n-1)/2).
 cols=(n//2-1)*r+1
 M=[[0]*cols for i in F]
 for k in range(cols):
  for t,a in enumerate(U):
   if k+t:M[k+t-1][k]=a*(k-(n-1)*two*t)%p
 base_rank=lin(M,p,False)[0]
 R=lin([u+[v] for u,v in zip(M,F)],p,False)[0]
 print("seed prime determinant full residual rank",seed,p,U,base_rank,R, "nonzero coefficients",sum(bool(x) for x in F),flush=True)
 assert (base_rank,R)==(cols,cols+1)
run(8321,10007)


def exact_U(seed):
 R,phi,j=point(seed)
 x=S.Symbol('x');dat=[]
 for q in range(r+1):
  ph=phi.copy();ph[leaf]=q
  diag=[(ph[a]-ph[b])/J for (a,b),J in zip(E,j)]
  dat.append((q,(C*S.diag(*diag)*C.T).det()))
 return S.Poly(S.interpolate(dat,x),x)
def abc(U,p):
 def mod(a): return int(a.p)*pow(int(a.q),-1,p)%p
 u=[mod(a) for a in reversed(U.all_coeffs())]
 x=U.gen;z=S.Symbol('z')
 F=S.Poly.from_list(list(reversed(u)),x,modulus=p)
 if F.degree()!=r or F.gcd(F.diff()).degree():return
 def chi(a):return (0 if a==0 else 1 if pow(a,(p-1)//2,p)==1 else -1)
 d=next(a for a in range(2,p) if chi(a)==-1)
 n1=p+1+sum(chi(polyval(u,x,p)) for x in range(p))
 n2=p*p+1
 for t in range(p):
  for v in range(p):
   y,w=0,0
   for a in reversed(u):y,w=(y*t+d*w*v+a)%p,(y*v+w*t)%p
   n2+=chi((y*y-d*w*w)%p)
 if degree==7:
  return finish(U,p,u,(n1,n2))
 assert p%3==1
 d=next(a for a in range(2,p) if pow(a,(p-1)//3,p)!=1)
 n3=p**3+1
 for t in range(p):
  for v in range(p):
   for w in range(p):
    A,B,C=0,0,0
    for a in reversed(u):
     A,B,C=(a+A*t+d*(B*w+C*v))%p,(A*v+B*t+d*C*w)%p,(A*w+B*v+C*t)%p
    norm=(A**3+d*B**3+d*d*C**3-3*d*A*B*C)%p
    n3+=chi(norm)
 if degree==9:
  return finish(U,p,u,(n1,n2,n3))
 assert p%4==1
 d=next(a for a in range(2,p) if pow(a,(p-1)//2,p)!=1)
 n4=p**4+1
 for t in range(p):
  for v in range(p):
   for w in range(p):
    for k in range(p):
     A,B,C,D=0,0,0,0
     for a in reversed(u):
      A,B,C,D=(a+A*t+d*(B*k+C*w+D*v))%p,(A*v+B*t+d*(C*k+D*w))%p,(A*w+B*v+C*t+d*D*k)%p,(A*k+B*w+C*v+D*t)%p
     norm0=(A*A+d*C*C-2*d*B*D)%p
     norm1=(2*A*C-B*B-d*D*D)%p
     n4+=chi((norm0*norm0-d*norm1*norm1)%p)
 return finish(U,p,u,(n1,n2,n3,n4))
def finish(U,p,u,counts):
 x=U.gen;z=S.Symbol('z')
 g=len(counts)
 power_sums=[None]+[p**k+1-N for k,N in enumerate(counts,1)]
 c=[1]
 for k in range(1,g+1):
  tot=-sum(c[k-i]*power_sums[i] for i in range(1,k+1))
  assert tot%k==0
  c.append(tot//k)
 P=S.Poly.from_list(c+[p**k*c[g-k] for k in range(1,g+1)],x)
 if not P.is_irreducible:return
 Q=S.Poly(S.resultant(P.as_expr(),S.expand(z**(2*g)*P.as_expr().subs(x,x/z)),x),z)
 fac=Q.factor_list()[1]
 if [f.as_expr() for f,m in fac if f.is_cyclotomic]!=[z-1]:return
 print('good reduction',p,u,counts,P.as_expr(),[(f.degree(),m) for f,m in fac],flush=True)
 return counts
if degree in (7,9,11):
 U=exact_U(8321)
 if degree==7:
  for p in S.primerange(7,100):
   try: answer=abc(U,p)
   except ValueError:continue
   if answer:break
  else:raise ValueError("no simple good reduction")
 else:
  p=43 if degree==9 else 13
  answer=abc(U,p)
  assert answer==((51,1907,80064) if degree==9 else (14,184,2162,29024))
