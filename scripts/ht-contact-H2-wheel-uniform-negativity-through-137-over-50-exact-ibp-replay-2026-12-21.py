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


Cspecs=[(m,e,0,0) for m in range(9) for e in (0,8)]
Cspecs += [(m,0,2,0) for m in range(3)]
Cspecs += [(0,0,0,1),(1,0,0,1),(2,0,0,1)]
def certificate(lo0,hi0,alphas):
 global lo,hi
 lo,hi=lo0,hi0
 assert len(alphas)==len(Cspecs) and all(isinstance(s,int) for s in alphas)
 corrected={k:dict(v) for k,v in groups.items()}
 for p,a in zip(Cspecs,alphas):
  for key,row in correction(*p).items():
   b0=corrected.setdefault(key,{})
   for e,v in row.items(): b0[e]=b0.get(e,QQ.zero)+a*v
 n=max(max(row) for row in corrected.values() if row)
 pp=[lo**j for j in range(n+1)];qq=[(hi-lo)**j for j in range(n+1)]
 M=[[sum((comb(j,s)*pp[j-s]*qq[s]*QQ(comb(k,s),comb(n,s)) for s in range(min(j,k)+1)),QQ.zero) for j in range(n+1)] for k in range(n+1)]
 def cvt(row):
  return [sum((a*M[k][j] for j,a in row.items() if a),QQ.zero) for k in range(n+1)]
 checks=0
 for key,row in corrected.items():
  if any(a>0 for a in row.values()):
   bb=cvt(row); checks+=len(bb);assert max(bb)<=0,key
 for k in range(N+1):assert max(cvt(corrected[(k,0,0)]))<0
 print("exact mixed-IBP certificate",lo,hi,"coefficient rows",len(corrected),"tested mixed coefficients",checks,"strict split basis rows",N+1,flush=True)
certificate(QQ(5,2),QQ(27,10),[100648000000000000000000,1100410000000000000000,-1736310000000000000000000,-1275730000000000000000,2073790000000000000000000,-556431000000000000000,1109810000000000000000000,-616808000000000000000,-3069710000000000000000000,385918000000000000000,3209260000000000000000000,-225317000000000000000,-6504700000000000000000000,1974570000000000000000,7878220000000000000000000,-2901000000000000000000,-3271170000000000000000000,1235850000000000000000,-3514280000000000000,6171940000000000000,-1977250000000000000,-790865000000000000000000,780500000000000000000000,1519920000000000000000000])
certificate(QQ(27,10),QQ(273,100),[3710220000000000000000000,4650980000000000000000,22062500000000000000000000,8739030000000000000000,-41679000000000000000000000,719520000000000000000,25503300000000000000000000,-2957570000000000000000,175195000000000000000000000,-58093500000000000000000,-573558000000000000000000000,186523000000000000000000,782011000000000000000000000,-254015000000000000000000,-517267000000000000000000000,167928000000000000000000,135490000000000000000000000,-43968900000000000000000,32016900000000000000,-71958800000000000000,42495200000000000000,-14525900000000000000000000,-9225910000000000000000000,2365040000000000000000000])
certificate(QQ(273,100),QQ(137,50),[5323060000000000000000000,2913900000000000000000,-5173150000000000000000000,-4713480000000000000000,6919310000000000000000000,9697390000000000000000,-25947100000000000000000000,7700800000000000000000,62574700000000000000000000,-19647200000000000000000,-52680400000000000000000000,16698700000000000000000,53647100000000000000000000,-17029600000000000000000,-62877100000000000000000000,19868900000000000000000,27168000000000000000000000,-8568030000000000000000,-3833610000000000000,6566650000000000000,-1021000000000000000,-6224030000000000000000000,7589010000000000000000000,-17203700000000000000000000])
