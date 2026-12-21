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
R4,tt,vv,bb,u=ring('tt,vv,bb,u',ZZ)
Jn=R4.from_dict({(i-l,19-l,k,j//2):v for (i,j,l,k),v in J.items() if v})
def corner(B,offset):
 raw=R4.from_dict({(i-l,offset-l,k,j):v for (i,j,l,k),v in B.items()});return raw
Tp4,Tm4,Un=[corner(Q,1) for Q in (Tp,Tm,Up)]
Pn=Tp4*Tm4
assert all(j%2==0 for i,k,l,j in Pn)
Pn=R4.from_dict({(i,k,l,j//2):v for (i,k,l,j),v in Pn.items()})
assert all(j==0 for i,k,l,j in Un)
print('compact corner degree structures',len(Jn),len(Pn),len(Un),flush=True)
pols=[]
for dx in (tt,vv):
 W=Jn.diff(dx)*Un*Pn-Jn*(6*Un.diff(dx)*Pn+7*Un*Pn.diff(dx))
 pols.append(W)
 print('full derivative terms',len(W),flush=True)
lo=QQ(17,40);hi=QQ(35869,81920)
def nmat(n):
 return [[sum((comb(i,j)*lo**(i-j)*(hi-lo)**j*QQ(comb(k,j),comb(n,j)) for j in range(min(i,k)+1)),QQ.zero) for i in range(n+1)] for k in range(n+1)]
NA=41;NU=15
BM=nmat(NA)
UM=[[QQ(comb(k,j),comb(NU,j)) if j<=k else QQ.zero for j in range(NU+1)] for k in range(NU+1)]
def basis(Q):
 # coefficient map (b-degree,u-degree) -> tensor Bernstein
 A=[[QQ.zero]*(NU+1) for _ in range(NA+1)]
 for (i,j),c in Q.items():
  assert i<=NA and j<=NU
  A[i][j]=QQ(c)
 tmp=[[sum((A[i][j]*u[j] for j in range(NU+1) if A[i][j]),QQ.zero) for u in UM] for i in range(NA+1)]
 return [sum((b[i]*tmp[i][j] for i in range(NA+1) if tmp[i][j]),QQ.zero) for b in BM for j in range(NU+1)]

def cache(W,level):
 lows={}; high={}
 hp=[hi**k for k in range(NA+1)]
 for (i,j,k,l),v in W.items():
  n=i+j
  if n<=level:lows.setdefault((i,j),{})[k,l]=v
  else:high[i,j]=high.get((i,j),QQ.zero)+abs(v)*hp[k]
 ini=basis(lows.pop((0,0))); assert max(ini)<0
 ls={k:[max(v,QQ.zero) for v in basis(L)] for k,L in lows.items()}
 ls={k:v for k,v in ls.items() if max(v)>0}
 print('positive part low monomials',[(k,float(max(W)/(-max(ini)))) for k,W in sorted(ls.items())],flush=True)
 return ini,ls,high
data=[cache(W,5) for W in pols]
def check(dx,dv):
 for base,low,high in data:
  px=[dx**k for k in range(32)]; py=[dv**k for k in range(32)]
  tail=sum(v*px[i]*py[j] for (i,j),v in high.items())
  out=[v+tail for v in base]
  for (i,j),vec in low.items():
   pp=px[i]*py[j]
   for k,v in enumerate(vec):out[k]+=v*pp
  if max(out)>=0:return False
 return True

for t0,v0 in [(QQ(1,16),QQ(1,64)),(QQ(1,32),QQ(1,128)),(QQ(1,64),QQ(1,256)),(QQ(1,128),QQ(1,512)),(QQ(1,256),QQ(1,1024))]:
 if check(t0,v0):
  print("verified explicit corner box",t0,v0,flush=True);break
else:raise ValueError("no corner box")

