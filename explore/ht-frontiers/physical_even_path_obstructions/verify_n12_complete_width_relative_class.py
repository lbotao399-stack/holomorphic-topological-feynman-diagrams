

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
wf=S.Integer(1);sf=S.Integer(1);ret=E.index((0,4));assert ret in J
fs=[S.expand(t.subs(a,1)) for t in fs]
qrel=S.Poly(S.expand((b*g*L).subs({a:1,w:wf})),b)
Lpoly=S.Poly(L.subs({a:1,w:wf}),b);gpoly=S.Poly(g.subs({a:1,w:wf}),b)
assert qrel.degree()==4 and S.gcd(qrel,qrel.diff()).degree()==0
# Exact local y^2=b q branch ordering and verifying its modulus really moves in w.
prel=[S.Poly(t,b) for t in fs]
r=[S.cancel(-t.nth(0)/t.nth(1)) for t in prel]
l=S.cancel((r[2]-r[0])*r[1]/((r[1]-r[0])*r[2]))
jj=S.cancel(256*(1-l+l*l)**3/(l*l*(1-l)**2))
assert l.subs(w,wf) not in (0,1) and jj.diff(w).subs(w,wf)!=0
print('relative j,j_w mod p',mod(jj.subs(w,wf)),mod(jj.diff(w).subs(w,wf)))
for f in prel:
 A=f.nth(1);B=f.nth(0)
 assert S.expand(S.diff(A,w)*B-A*S.diff(B,w))!=0
Q4,Q3=mod(qrel.nth(4)),mod(qrel.nth(3));assert Q4
basis=Q3*pow(2*Q4,-1,P)%P

# Base active width w=1; construct actual signed ten-mark numerator at 8 x,y,z corners.
A3=[E.index(x) for x in ((0,8),(1,2),(2,3),(5,6))]
Bz=[X for X in product(range(2),repeat=3)]
X0={}
Cj=C[:,ret]
Mbase=M0-Cj*Cj.T
for z0 in Bz:
 R0=Mbase-sum((D*C[:,e]*C[:,e].T for e,j in zip(A3,z0) if not j),S.zeros(8))
 R1=R0+Cj*Cj.T
 d0,d1=R0.det(),R1.det()
 Q0,Q1=R0.inv()*d0,R1.inv()*d1
 U0=Ci.T*Q0*Ci;U1=Ci.T*Q1*Ci
 T0=Ci.T*Q0*Cj
 assert T0==Ci.T*Q1*Cj
 X0[z0]=(mod(d0),mod(d1-d0),[list(map(mod,row)) for row in U0.tolist()],[list(map(mod,row)) for row in (U1-U0).tolist()],list(map(mod,T0)))
def numerator(bb):
 FV={}
 for k,(d0,d1,U,V,T) in X0.items():
  F=[[0]*12 for _ in range(12)]
  for i in range(8):
   for j in range(8):
    F[i][j]=(U[i][j]+bb*V[i][j])%P
   for jj in range(8,12):F[i][jj]=F[jj][i]=bb*T[i]%P
  for i in range(8,12):
   for j in range(i+1,12):F[i][j]=F[j][i]=-bb*d0%P
  FV[k]=F
 FC={}
 for k in Bz:
  sel=[(((-1)**sum(i-j for i,j in zip(k,l))),FV[l]) for l in Bz if all(j<=i for i,j in zip(k,l))]
  FC[k]=[[sum(e*M[i][j] for e,M in sel)%P for j in range(12)] for i in range(12)]
 @lru_cache(None)
 def hf(I):
  if not I:return {(0,0,0):1}
  i,*K=I;out={}
  for j,k in enumerate(K):
   H=hf(tuple(K[:j]+K[j+1:]))
   for a in Bz:
    x=FC[a][i][k]
    if not x:continue
    for b,y in H.items():
     e=tuple(i+j for i,j in zip(a,b))
     out[e]=(out.get(e,0)+x*y)%P
  return {a:x for a,x in out.items() if x}
 out=hf(tuple(range(12)))
 assert all(max(x)<=5 for x in out)
 return out
# affine z coefficients A,Z from det corners at fixed b,w.
U,V=[[S.Poly(x.subs({a:1,w:wf}),b) for x in A] for A in (U,V)]
def pjet(PP,x):
 return mod(PP.eval(x)),mod(PP.diff().eval(x))
from math import comb
h=6; Es=5; eL=2*h-1; eg=3*h-2; deg=Es+eL+2*eg; nu=S.Rational(2*h+3,2)
cb={}
for i,j in product(range(h),repeat=2):
 beta=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 for k in range(min(i,j)+1):cb[i,j,k]=mod(beta*comb(i,k)*S.binomial(j+1-nu,j-k)*(-1)**k)
db={(i+j,k):mod(S.binomial(nu-2-i-j,k)) for i,j in product(range(h),repeat=2) for k in range(2*h+1)}
def lin(n,a,b,k):return comb(n,k)*pow(a,n-k,P)*pow(b,k,P)%P if k<=n else 0
def conv(*F):
 G=[1]+[0]*(2*h)
 for H in F:G=[sum(G[j]*H[i-j] for j in range(i+1))%P for i in range(2*h+1)]
 return G
def row(bb):
 u,v=[[mod(x.eval(bb)) for x in A] for A in [U,V]]
 ell,eld=pjet(Lpoly,bb);gg,ggd=pjet(gpoly,bb)
 if not ell or not gg:return
 zz=-u[4]*pow(ell,-1,P)%P
 dd=(u[3]+v[3]*zz)%P;cc=(u[2]+v[2]*zz)%P;bbx=(u[1]+v[1]*zz)%P
 assert dd*ell%P==gg
 H=numerator(bb);hd={}
 for (i,j,k),value in H.items():hd.setdefault((i,j),[0]*h)[k]=value
 f=0
 for (i,j),H in hd.items():
  AA=[sum(H[k]*comb(k,q)*pow(zz,k-q,P) for k in range(q,h))%P for q in range(2*h+1)]
  for k in range(min(i,j)+1):
   BB=[lin(j-k,bbx,v[1],q) for q in range(2*h+1)]
   CC=[lin(i-k,-cc,-v[2],q) for q in range(2*h+1)]
   DD=[db[i+j,q]*pow(dd,h-1-i-j-q,P)*pow(v[3],q,P)%P for q in range(2*h+1)]
   f=(f+conv(AA,BB,CC,DD)[2*h-2*k]*cb[i,j,k]*pow(ell,2*k-2*h-1,P))%P
 qq,qqd=pjet(qrel,bb)
 logs=(Es*pow(bb,-1,P)+eL*eld*pow(ell,-1,P)+eg*ggd*pow(gg,-1,P))%P
 inv=pow(pow(bb,Es,P)*pow(ell,eL,P)*pow(gg,eg,P)%P,-1,P)
 return [inv*(qq*j*pow(bb,j-1,P)+pow(bb,j,P)*(qqd*pow(2,-1,P)-qq*logs))%P for j in range(deg)]+[1,(bb*bb+basis*bb)%P,(pow(pow(bb,-1,P)-1000,Es,P)*f*gg)%P]
rows=[]
for k in range(1,deg+12):
 q0=row(k)
 if q0 is not None:rows.append(q0)
assert len(rows)>=deg+3
m=0
for j in range(deg+2):
 i=next(k for k in range(m,len(rows)) if rows[k][j])
 rows[m],rows[i]=rows[i],rows[m]
 inv=pow(rows[m][j],-1,P);rows[m]=[x*inv%P for x in rows[m]]
 for i in range(len(rows)):
  if i==m:continue
  a=rows[i][j]
  rows[i]=[(x-a*y)%P for x,y in zip(rows[i],rows[m])]
 m+=1
assert m==deg+2 and not any(any(r) for r in rows[m:])
rr=tuple(rows[i][-1] for i in range(m-2,m))
print('relative quotient at w=1',P,m,rr)
assert rr=={1000003:(173660,864753),1000033:(155696,596741)}[P]
old={1000003:(938839,337877),1000033:(622681,117119)}[P]
span=(old[0]*rr[1]-old[1]*rr[0])%P
assert span=={1000003:862392,1000033:662841}[P]
print('two physical relative classes in the same elliptic basis span:', span)
