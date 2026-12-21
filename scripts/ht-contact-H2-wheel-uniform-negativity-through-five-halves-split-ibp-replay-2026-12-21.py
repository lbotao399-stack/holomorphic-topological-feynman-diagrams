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
M=sum((b*b.T*c for b,c in zip(B,[b,r,b,t,1+y,1-y,g*t,1])),S.zeros(4))
MR=sum((b*b.T*c for b,c in zip(B,[b,r,b,g*t,1-y,1+y,t,1])),S.zeros(4))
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
P0=Praw+S.Poly.from_dict({(i,j,k,j-l,u):((-1)**i)*c for (i,j,k,l,u),c in Praw.terms()},(y,t,r,g,b))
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
bc={}
from math import comb
for k in range(N+1):
 for (i,j,l,u),c in J.items():
  j//=2
  if j<=k:
   key=k,i,l,u
   bc[key]=bc.get(key,QQ.zero)+c*QQ(comb(k,j),comb(N,j))
print('raw ratio power signs',sum(v>0 for v in bc.values()),sum(v<0 for v in bc.values()),flush=True)

D_b=max(u for i,j,l,u in J.keys())
print('fused degree',D_b,flush=True)
groups={}
for (k,i,l,u),v in bc.items():
 if v:groups.setdefault((k,i,l),{})[u]=v
print('rows with any positive b power',sum(any(v>0 for v in a.values()) for a in groups.values()),'rows',len(groups),flush=True)




lo=QQ(9,4);hi=QQ(5,2)
Ppair=Tp*Tm
from functools import lru_cache
@lru_cache(None)
def ck(n,d):return QQ(comb(n,d))
def bBern(row,n):
 aff=[sum((v*comb(i,j)*lo**(i-j)*(hi-lo)**j for i,v in row.items() if i>=j),QQ.zero) for j in range(n+1)]
 return [sum((aff[j]*QQ(comb(i,j),comb(n,j)) for j in range(i+1)),QQ.zero) for i in range(n+1)]
@lru_cache(None)
def baseBern(key,n):
 return bBern(groups.get(key,{}),n)
def correction(mu,e,kexp,hs):
 # candidate P^k times positive outer pure monomial, b powers, y²^mu
 outer=17-2*kexp
 pp=(z**outer+(z*G)**outer)*B0**e*(4*B0-9)**hs*Y**(2*mu)*Ppair**kexp
 add=Ppair*((1-4*Y*Y)*pp+Y*(1-Y*Y)*pp.diff(Y))-6*Y*(1-Y*Y)*Ppair.diff(Y)*pp
 gr={}
 for idx in range(N+1):
  for (i,j,l,u),value in add.items():
   assert j%2==0
   j//=2
   if j<=idx:
    row=gr.setdefault((idx,i,l),{})
    row[u]=row.get(u,QQ.zero)+value*QQ(comb(idx,j),comb(N,j))
 return gr
badrows=[]
for key,row in groups.items():
 if all(v<0 for v in row.values()):continue
 if max(baseBern(key,max(row)))>0:badrows.append(key)
print('original positive rows',badrows,flush=True)
def tryone(mu,e,ks,hs):
 C=correction(mu,e,ks,hs)
 lb=QQ.zero;ub=None
 off=0
 for key in set(C)|set(badrows):
  row=C.get(key,{})
  n=max(max(row,default=0),max(groups.get(key,{}),default=0))
  b0=baseBern(key,n);d=bBern(row,n)
  for a,c in zip(b0,d):
   if c<0: lb=max(lb,a/(-c))
   elif c>0: ub=(-a/c) if ub is None else min(ub,-a/c)
   elif a>0:off+=1
 if off==0 and ub is not None and 0<=lb<=ub:
  print('PASS candidate',mu,e,ks,hs,'coef range',lb,ub,flush=True);return True
 print('candidate',mu,e,ks,hs,'unaffected positives',off,'lb/ub approx',float(lb),float(ub) if ub is not None else None,flush=True)
 return False

def checkinterval(A,B,alpha0=None):
 global lo,hi,badrows
 lo,hi=A,B
 baseBern.cache_clear()
 badrows=[]
 for key,row in groups.items():
  if all(v<0 for v in row.values()):continue
  if max(baseBern(key,max(row)))>0:badrows.append(key)
 C=correction(0,0,0,1)
 lb=QQ.zero;ub=None;off=0
 for key in set(C)|set(badrows):
  row=C.get(key,{})
  n=max(max(row,default=0),max(groups.get(key,{}),default=0))
  va=baseBern(key,n);dd=bBern(row,n)
  for a,c in zip(va,dd):
   if c<0:lb=max(lb,a/(-c))
   elif c>0: ub=-a/c if ub is None else min(ub,-a/c)
   elif a>0:off+=1
  if alpha0 is not None: assert max(a+alpha0*c for a,c in zip(va,dd))<=0
 if alpha0 is not None:
  assert off==0 and lb<=alpha0<=ub
  assert all((k,0,0) not in C and max(baseBern((k,0,0),max(groups[(k,0,0)])))<0 for k in range(14))
 print('cert interval',A,B,'bad-old',len(badrows),'off',off,'lb',float(lb),'ub',float(ub) if ub is not None else None,'certifiable',off==0 and ub is not None and lb<=ub,'integer scale',scale,flush=True)
 return lb,ub,off
checkinterval(QQ(9,4),QQ(5,2),QQ(10**22))
