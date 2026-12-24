

from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000
M0=C*S.diag(*[D if e in I or e==16 else 1 for e in range(17)])*C.T
Ci=C[:,I]

A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
def forms(M0):
 def calc(z,w):
  M=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(z-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(w-1)*D*C[:,A3[3]]*C[:,A3[3]].T
  Q=D*C[:,A3[0]]*C[:,A3[0]].T;R=D*C[:,A3[1]]*C[:,A3[1]].T
  a=M.det(); b=(M+Q).det()-a; c=(M+R).det()-a
  d=(M+Q+R).det()-a-b-c
  L=D*a*(C[:,A3[0]].T*M.inv()*C[:,A3[1]])[0]
  assert b*c-a*d==L**2
  return (a,b,c,d,L)
 A=calc(0,0); Z=tuple(b-a for a,b in zip(A,calc(1,0))); W=tuple(b-a for a,b in zip(A,calc(0,1)))
 ZW=tuple(d-a-b-c for a,b,c,d in zip(A,Z,W,calc(1,1)))
 return A,Z,W,ZW

a,b,z,w=S.symbols("a b z w")
es=[E.index((8,9)),E.index((0,4))]
assert es[0] in I and es[1] not in I and all(e not in A3 for e in es)
def interpolation(bits,vals):
 return tuple(sum(vals[i][k]*S.prod(x if i[j] else 1-x for j,x in enumerate(bits)) for i in vals) for k in range(len(next(iter(vals.values())))))
from itertools import product
ff={}
for i in product(range(2),repeat=2):
 MM=M0+sum(((i[j]-1)*(D if j==0 else 1)*C[:,e]*C[:,e].T for j,e in enumerate(es)),S.zeros(8))
 ff[i]=forms(MM)
G=[interpolation((a,b),{i:ff[i][j] for i in ff}) for j in range(4)]
A,Z,W,ZW=G
U=[S.expand(x+w*y) for x,y in zip(A,W)]
V=[S.expand(x+w*y) for x,y in zip(Z,ZW)]
L=V[4];g=S.factor(U[3]*L-V[3]*U[4]);print('g factors',g)

fs=[x for x,e in S.factor_list(g*L)[1] if x.has(w)]
assert len(fs)==3 and all(S.degree(f,w)==1 for f in fs)
As=[S.Poly(f,w).nth(1) for f in fs]; Bs=[S.Poly(f,w).nth(0) for f in fs]
ds=[S.expand(As[i]*Bs[j]-As[j]*Bs[i]) for i,j in [(0,1),(0,2),(1,2)]]
F=S.Poly(S.prod(As)*S.prod(ds),a,b)
F0=S.Poly(F.eval(b,0),a);F1=S.Poly(F.eval(b,1),a)

import sys
P=int(sys.argv[1]) if len(sys.argv)>1 else 1000003
def mod(x):
 x=S.Rational(x);return int(x.p)*pow(int(x.q),-1,P)%P

h=7;nu=S.Rational(2*h+3,2)
kappa=S.Rational(1,2);kk=1000+kappa;wf=S.Integer(1)
ret=E.index((0,4));assert ret in J
fs9=[S.expand(t.subs(a,1)) for t in fs]
qqrel=S.expand(((1-kk*b)*g*L).subs(a,1))
qrel=S.Poly(qqrel.subs(w,1),b)
assert qrel.degree()==4 and S.gcd(qrel,qrel.diff()).degree()==0
Lpoly=S.Poly(L.subs({a:1,w:1}),b);gpoly=S.Poly(g.subs({a:1,w:1}),b)
assert Lpoly.eval(0)!=0 and gpoly.eval(0)!=0
r=[]
for j0 in fs9:
 pp=S.Poly(j0,b);r.append(S.cancel(-pp.nth(0)/pp.nth(1)))
r0=1/kk
lam=S.cancel((r[2]-r[0])*(r[1]-r0)/((r[1]-r[0])*(r[2]-r0)))
jj=S.cancel(256*(1-lam+lam*lam)**3/(lam*lam*(1-lam)**2))
j0,j1=mod(jj.subs(w,1)),mod(S.diff(jj,w).subs(w,1))
assert j1
print('relative j,j_w',j0,j1)
Q4,Q3=mod(qrel.nth(4)),mod(qrel.nth(3));assert Q4
basis=Q3*pow(2*Q4,-1,P)%P
class J0:
 __slots__=('a','b')
 def __init__(x,a,b=0):x.a=int(a)%P;x.b=int(b)%P
 def __add__(x,y):
  if not isinstance(y,J0):y=J0(y)
  return J0(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return J0(-x.a,-x.b)
 def __sub__(x,y):return x+-y
 def __rsub__(x,y):return y+-x
 def __mul__(x,y):
  if not isinstance(y,J0):y=J0(y)
  return J0(x.a*y.a,x.a*y.b+x.b*y.a)
 __rmul__=__mul__
 def __pow__(x,j):
  if j==0:return J0(1)
  return J0(pow(x.a,j,P),j*pow(x.a,j-1,P)*x.b)
 def __bool__(x):return bool(x.a or x.b)
def toJ(x):
 return J0(mod(x.subs({a:1,w:1})),mod(S.diff(x,w).subs({a:1,w:1})))
Uj,Vj=[[ [toJ(t.expand().coeff(b,j)) for j in range(2)] for t in A] for A in (U,V)]
assert all(S.degree(t,b)<=1 for A in (U,V) for t in A)
A3=[E.index(x) for x in ((0,8),(1,2),(2,3),(5,6))]
Bz=list(product(range(2),repeat=3))
Cj=C[:,ret];Mbase=M0-Cj*Cj.T
# b affine cube and w affine jet of its exact adjugate and determinant at (w=1).
X={}
for bits in Bz:
 data=[]
 for ww in [1,2]:
  R0=Mbase+(ww-1)*D*C[:,A3[3]]*C[:,A3[3]].T-sum((D*C[:,ee]*C[:,ee].T for ee,j in zip(A3,bits) if not j),S.zeros(8))
  R1=R0+Cj*Cj.T
  d0,d1=R0.det(),R1.det()
  Q0,Q1=R0.inv()*d0,R1.inv()*d1
  U0,U1=Ci.T*Q0*Ci,Ci.T*Q1*Ci
  T0=Ci.T*Q0*Cj
  assert T0==Ci.T*Q1*Cj
  data.append((d0,U0,U1-U0,T0))
 d0,U0,U1,T0=data[0];d1,V0,V1,T1=data[1]
 X[bits]=(J0(mod(d0),mod(d1-d0)),
          [[J0(mod(U0[i,j]),mod(V0[i,j]-U0[i,j])) for j in range(8)] for i in range(8)],
          [[J0(mod(U1[i,j]),mod(V1[i,j]-U1[i,j])) for j in range(8)] for i in range(8)],
          [J0(mod(T0[i]),mod(T1[i]-T0[i])) for i in range(8)])
def numerator(bb):
 FV={}
 for bits,(d0,U,V,T) in X.items():
  F=[[J0(0)]*14 for _ in range(14)]
  for i in range(8):
   for j in range(8):F[i][j]=U[i][j]+bb*V[i][j]
   for j in range(8,14):F[i][j]=F[j][i]=bb*T[i]
  for i in range(8,14):
   for j in range(i+1,14):F[i][j]=F[j][i]=-bb*d0
  FV[bits]=F
 FC={}
 for bits in Bz:
  sel=[(((-1)**sum(i-j for i,j in zip(bits,l))),FV[l]) for l in Bz if all(j<=i for i,j in zip(bits,l))]
  FC[bits]=[[sum(e*M[i][j] for e,M in sel) for j in range(14)] for i in range(14)]
 @lru_cache(None)
 def hf(I):
  if not I:return {(0,0,0):J0(1)}
  i,*K=I;out={}
  for j,k in enumerate(K):
   T=hf(tuple(K[:j]+K[j+1:]))
   for a in Bz:
    x=FC[a][i][k]
    if not x:continue
    for b,y in T.items():
     e=tuple(u+v for u,v in zip(a,b));out[e]=out.get(e,J0(0))+x*y
  return {k:v for k,v in out.items() if v}
 out=hf(tuple(range(14))); assert all(max(e)<=6 for e in out)
 return out
from math import comb
cb={}
for i,j in product(range(h),repeat=2):
 beta=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 for k in range(min(i,j)+1):cb[i,j,k]=mod(beta*comb(i,k)*S.binomial(j+1-nu,j-k)*(-1)**k)
db={(i+j,k):mod(S.binomial(nu-2-i-j,k)) for i,j in product(range(h),repeat=2) for k in range(2*h+1)}
def lin(n,a,b,k):return comb(n,k)*a**(n-k)*b**k if k<=n else J0(0)
def conv(*F):
 G=[J0(1)]+[J0(0)]*(2*h)
 for H in F:G=[sum(G[j]*H[i-j] for j in range(i+1)) for i in range(2*h+1)]
 return G
def pjet(PP,x):return mod(PP.eval(x)),mod(PP.diff().eval(x))
def row(bb):
 u,v=[[f+bb*g for f,g in A] for A in [Uj,Vj]]
 ell=v[4]
 if not ell.a:return
 zz=-u[4]*ell**(-1)
 dd=u[3]+v[3]*zz;cc=u[2]+v[2]*zz;bx=u[1]+v[1]*zz
 if not dd.a:return
 yfac=(1-mod(kk)*bb)%P
 if not yfac:return
 g=dd*ell;q=g*ell*yfac
 H=numerator(bb);hd={}
 for (i,j,k),val in H.items():hd.setdefault((i,j),[J0(0)]*h)[k]=val
 f=J0(0)
 for (i,j),HH in hd.items():
  AA=[sum(HH[k]*comb(k,r)*zz**(k-r) for k in range(r,h)) for r in range(2*h+1)]
  for k in range(min(i,j)+1):
   BB=[lin(j-k,bx,v[1],r) for r in range(2*h+1)]
   CC=[lin(i-k,-cc,-v[2],r) for r in range(2*h+1)]
   DD=[db[i+j,r]*dd**(h-1-i-j-r)*v[3]**r for r in range(2*h+1)]
   f+=conv(AA,BB,CC,DD)[2*h-2*k]*cb[i,j,k]*ell**(2*k-2*h-1)
 RR=f*g*pow(yfac,7,P)*pow(bb,-7,P)
 R0=RR.a
 R1=(RR.b-RR.a*q.b*pow(2*q.a,-1,P))%P
 qa,qap=pjet(qrel,bb);assert qa==q.a
 L,Ld=pjet(Lpoly,bb);G,Gd=pjet(gpoly,bb)
 rows=[]
 for j in range(2):
  eL,eg=13+j,19+j;deg=3+eL+2*eg
  logs=(3*pow(bb,-1,P)+eL*Ld*pow(L,-1,P)+eg*Gd*pow(G,-1,P))%P
  inv=pow(pow(bb,3,P)*pow(L,eL,P)*pow(G,eg,P)%P,-1,P)
  rows.append([inv*(qa*i*pow(bb,i-1,P)+pow(bb,i,P)*(qap*pow(2,-1,P)-qa*logs))%P for i in range(deg)]+[1,(bb*bb+basis*bb)%P,pow(bb,-1,P),[R0,R1][j]])
 return rows
rows=[[],[]]
for i in range(1,70):
 z=row(i)
 if z:
  for j in range(2):rows[j].append(z[j])
def reduce(rows):
 m=0; n=len(rows[0])-1
 for j in range(n):
  i=next(i for i in range(m,len(rows)) if rows[i][j])
  rows[m],rows[i]=rows[i],rows[m]
  inv=pow(rows[m][j],-1,P);rows[m]=[x*inv%P for x in rows[m]]
  for i in range(len(rows)):
   if i==m:continue
   a=rows[i][j];rows[i]=[(x-a*y)%P for x,y in zip(rows[i],rows[m])]
  m+=1
 assert m==n and not any(any(z) for z in rows[m:])
 return m,tuple(rows[i][-1] for i in range(m-3,m))
base,deriv=map(reduce,rows)
print("rank, quotient",base,deriv)
assert base[0]==57 and deriv[0]==60 and len(rows[0])>=61 and len(rows[1])>=61
C0=base[1][2];C1=deriv[1][2]
assert C0
rel=tuple((x-C1*pow(C0,-1,P)*y)%P for x,y in zip(deriv[1][:2],base[1][:2]))
print("residue-normalized derivative quotient modulo scale",rel)
assert rel=={1000003:(998595,568676),1000033:(755095,565680)}[P]
