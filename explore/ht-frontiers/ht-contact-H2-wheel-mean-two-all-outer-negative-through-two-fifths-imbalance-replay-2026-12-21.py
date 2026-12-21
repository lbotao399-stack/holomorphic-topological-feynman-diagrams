import sympy as S
from itertools import permutations, combinations_with_replacement, product
from collections import defaultdict
N=4; Bv=S.symbols('B0:8'); U=S.symbols('U0:4')
bare=[(1,2),(2,3),(3,4)]
short=[(0,1),(0,2),(0,3),(0,4),(1,4)]
edges=bare+short
def inc(e):
 i,j=e;return S.Matrix([int(k==j)-int(k==i) for k in range(1,5)])
B=[inc(e) for e in edges]
S0=sum((v*v.T for v in B),S.zeros(4))
T0=S0.det();C0=S0.inv()
p=B[0];q=B[2]
AA=(p.T*C0*p)[0];BB=(q.T*C0*q)[0];DD=(p.T*C0*q)[0]
print('tree',T0,'cov',AA,BB,DD,'gamma',DD**2/(AA*BB),flush=True)
def wedge(a,b):
 out=defaultdict(lambda:S.Integer(0))
 for I,x in a.items():
  for J,y in b.items():
   if set(I)&set(J):continue
   sg=(-1)**sum(i>j for i in I for j in J)
   out[tuple(sorted(I+J))]+=sg*x*y
 return {I:c for I,c in out.items() if c}
def prim(v,h):
 p=[(v.T*S.Matrix(Bv[i::2]))[0] for i in range(2)]+[(v.T*S.Matrix(U))[0]/2]
 forms=[{(3*i+j,):v[i] for i in range(4) if v[i] and 3*i+j!=11} for j in range(3)]
 if h is None:
  out=defaultdict(lambda:S.Integer(0))
  for j in range(3):
   k,l=[a for a in range(3) if a!=j]
   for I,c in wedge(forms[k],forms[l]).items():out[I]+=(-1)**j*p[j]*c
  return out
 if h==0:
  return {**{I:-p[1]*x for I,x in forms[2].items()},**{I:p[2]*x for I,x in forms[1].items()}}
 return {**{I:p[0]*x for I,x in forms[2].items()},**{I:-p[2]*x for I,x in forms[0].items()}}
def cofactor(COL):
 F={():S.Integer(1)}
 for b0,h in zip(B,[None]*3+list(COL)):
  F=wedge(F,prim(b0,h))
 return S.Poly(S.cancel(-2*F.get(tuple(range(11)),0)/U[-1]),*Bv,*U)
def contraction(L,C):
 if not L:return S.Integer(1)
 return sum(S.prod(C[a,b] for a,b in zip(L,p0)) for p0 in permutations(range(4),len(L))) if False else None
from functools import lru_cache
@lru_cache(None)
def small(E,L):
 if not E:return S.Integer(1)
 a=E[0]
 return sum(C0[a,b]*small(E[1:],L[:j]+L[j+1:]) for j,b in enumerate(L))

COL=(0,0,0,1,0);P=cofactor(COL)



y,t,r,g,b=S.symbols('y t r g b')
M=sum((b*b.T*c for b,c in zip(B,[2+b,r,2-b,t,1+y,1-y,g*t,1])),S.zeros(4))
MR=sum((b*b.T*c for b,c in zip(B,[2-b,r,2+b,g*t,1-y,1+y,t,1])),S.zeros(4))
dpol=S.Poly(M.det(),r);T=dpol.nth(0);U=dpol.nth(1)
assert S.expand(MR.det()-M.det())==0
print('T,U',S.factor(T),S.factor(U),flush=True)
def evalraw(M):
 N=M.adjugate().applyfunc(S.expand)
 def raw_angle(Pp,Pq):
  Npq=(Pp.T*N*Pq)[0]
  N1=[N[i,0] for i in range(4)]+[(Pq.T*N[:,0])[0]]
  Np=[(N*Pp)[i] for i in range(4)]+[(Pq.T*N*Pp)[0]]
  tmp=S.Poly(0,y,t,r,g,b)
  for ex,c in P.terms():
   a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
   a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
   u=[i for i in range(4) for _ in range(ex[8+i])]
   if a1:continue
   a2.append(4)
   top=(N[u[0],u[1]]*N[u[2],u[3]]+N[u[0],u[2]]*N[u[1],u[3]]+N[u[0],u[3]]*N[u[1],u[2]])/4
   ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
   tmp+=S.Poly(top,y,t,r,g,b)*S.Poly(ho,y,t,r,g,b)*S.Poly(c*Npq,y,t,r,g,b)
  return tmp
 return raw_angle(p,q)-raw_angle(q,p)
Praw=evalraw(M)
assert all(j>=l for (i,j,k,l,u),c in Praw.terms())
P0=Praw+S.Poly.from_dict({(i,j,k,j-l,u):((-1)**(i+u))*c for (i,j,k,l,u),c in Praw.terms()},(y,t,r,g,b))
assert P0.degree(r)<=6
print('raw terms',len(P0.terms()),flush=True)

beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
from sympy.polys.rings import ring
from sympy.polys.domains import QQ,ZZ
RR,z,Y,G,B0=ring('z,Y,G,B0',ZZ)
conv=lambda q:RR.from_expr(q.subs({t:z.as_expr(),y:Y.as_expr(),g:G.as_expr(),b:B0.as_expr()}))
Tm=conv(T.subs(y,-y));Tp=conv(T);Up=conv(U)

def mp(a,b,n):
 for _ in range(n):a*=b
 return a

scale=1
for (i,j,k,l,u),c in P0.terms():scale=S.ilcm(scale,(c*beta(k)).q)
parts=[{} for _ in range(7)]
for (i,j,k,l,u),c in P0.terms():parts[k][(j,i,l,u)]=int(scale*c*beta(k))
plus=RR.zero
for m in reversed(range(7)):
 plus=Tp*plus+mp(RR.from_dict(parts[m]),Up,6-m)
 print('clearing m',m,'terms',len(plus),flush=True)
plus=mp(plus,Tm,7)
J=plus+RR.from_dict({(i,j,l,u):(-1)**j*c for (i,j,l,u),c in plus.items()})
assert all(j%2==0 for i,j,l,u in J.keys())
N=max(j//2 for i,j,l,u in J.keys()); D=max(i for i,j,l,u in J.keys())

DD=max(l for i,j,l,u in J.keys())
print('symbolic cleared dimensions',D,N,DD,'terms',len(J),flush=True)

from math import comb
spec=[(m,e,k) for k in (0,1) for m in range(4 if k==0 else 2) for e in range(4)]
alpha=[5624000000000000000000,-4156000000000000000000,-38880000000000000000000,57530000000000000000000,-6840000000000000000000,292200000000000000000,77700000000000000000000,-132200000000000000000000,1335000000000000000000,11620000000000000000000,-70180000000000000000000,114700000000000000000000,4229000000000000000000,-12900000000000000000000,5942000000000000000000,-10290000000000000000000,-2265000000000000000000,94790000000000000000000,160400000000000000000000,-979500000000000000000000,15390000000000000000000,-70140000000000000000000,-243900000000000000000000,845700000000000000000000]
assert len(spec)==len(alpha)==24
Ppair=Tp*Tm
S0=RR.zero
for (m,e,k),v in zip(spec,alpha):
 S0+=v*(z**k*(z*G)**17+(-1)**e*z**17*(z*G)**k)*B0**e*Y**(2*m)
Corr=Ppair*((1-4*Y*Y)*S0+Y*(1-Y*Y)*S0.diff(Y))-6*Y*(1-Y*Y)*Ppair.diff(Y)*S0
J1=J+Corr
assert all(j%2==0 and j//2<=N and i>=l for i,j,l,b0 in J1.keys())
groups={}
for k in range(N+1):
 for (i,j,l,b0),v in J1.items():
  j//=2
  if j<=k:
   row=groups.setdefault((k,i,l),{})
   row[b0]=row.get(b0,QQ.zero)+v*QQ(comb(k,j),comb(N,j))
n=max(max(row) for row in groups.values() if row)
H=QQ(2,5)
M=[[H**j*QQ(comb(k,j),comb(n,j)) if j<=k else QQ.zero for j in range(n+1)] for k in range(n+1)]
def coeff(row):
 return [sum((v*M[k][j] for j,v in row.items() if v),QQ.zero) for k in range(n+1)]
mixed=0
for key,row in groups.items():
 if any(v>0 for v in row.values()):
  c=coeff(row); assert max(c)<=0,key
  mixed+=len(c)
for k in range(N+1):
 assert max(coeff(groups[(k,0,0)]))<0
print('exact mean-two IBP h<=2/5',len(groups),'mixed coefficients',mixed,'strict split rows',N+1,flush=True)

