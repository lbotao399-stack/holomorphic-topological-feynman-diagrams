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



y,t,r=S.symbols('y t r') # t denotes b in this one-parameter specialization
M=sum((b*b.T*c for b,c in zip(B,[t,r,t,1,1+y,1-y,t,1])),S.zeros(4))
MR=sum((b*b.T*c for b,c in zip(B,[t,r,t,t,1-y,1+y,1,1])),S.zeros(4))
dpol=S.Poly(M.det(),r);T=dpol.nth(0);U=dpol.nth(1)
assert S.expand(MR.det()-M.det())==0
print('T,U',S.factor(T),S.factor(U),flush=True)
def evalraw(M):
 N=M.adjugate().applyfunc(S.expand)
 def raw_angle(Pp,Pq):
  Npq=(Pp.T*N*Pq)[0]
  N1=[N[i,0] for i in range(4)]+[(Pq.T*N[:,0])[0]]
  Np=[(N*Pp)[i] for i in range(4)]+[(Pq.T*N*Pp)[0]]
  tmp=S.Poly(0,y,t,r)
  for ex,c in P.terms():
   a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
   a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
   u=[i for i in range(4) for _ in range(ex[8+i])]
   if a1:continue
   a2.append(4)
   top=(N[u[0],u[1]]*N[u[2],u[3]]+N[u[0],u[2]]*N[u[1],u[3]]+N[u[0],u[3]]*N[u[1],u[2]])/4
   ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
   tmp+=S.Poly(top,y,t,r)*S.Poly(ho,y,t,r)*S.Poly(c*Npq,y,t,r)
  return tmp
 return raw_angle(p,q)-raw_angle(q,p)
P0=evalraw(M)+evalraw(MR)
assert P0.degree(r)<=6
print('raw terms',len(P0.terms()),flush=True)

beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
RR,z,Y=ring('z,Y',QQ)
conv=lambda q:RR.from_expr(q.subs({t:z.as_expr(),y:Y.as_expr()}))
Tm=conv(T.subs(y,-y));Tp=conv(T);Up=conv(U)
plus=RR.zero;minus=RR.zero
for m in range(7):
 Hm=sum(c*y**i*t**j for (i,j,k),c in P0.terms() if k==m)
 plus+=conv(Hm)*QQ.convert(beta(m))*Tp**m*Up**(6-m)
 minus+=conv(Hm.subs(y,-y))*QQ.convert(beta(m))*Tm**m*Up**(6-m)
J=plus*Tm**7+minus*Tp**7
assert all(j%2==0 for i,j in J.keys())
N=max(j//2 for i,j in J.keys()); D=max(i for i,j in J.keys())
good=[]; pols=[]
for k in range(N+1):
 out={}
 for (i,j),c in J.items():
  j//=2
  if j<=k:out[i]=out.get(i,QQ.zero)+c*QQ(int(S.binomial(k,j)),int(S.binomial(N,j)))
 plusc=sum(v>0 for v in out.values()); negc=sum(v<0 for v in out.values())
 good.append((plusc,negc)); pols.append(out)
print('evenized point polynomial degrees',D,N,'sign counts in Bernstein y²',good,flush=True)


lv=[]
for w in pols:
 sg=[S.sign(int(w[j].numerator)) for j in sorted(w,reverse=True) if w[j]]
 lv.append(sum(a!=b for a,b in zip(sg,sg[1:])))
print('positive root Descartes variations',lv,flush=True)
lead=sum(S.Rational(c.numerator,c.denominator)*S.Symbol('u')**(j//2) for (i,j),c in J.items() if i==54)
print('leading numerator factor',S.factor(lead),flush=True)

Den=Up**6*Tp**7*Tm**7
Num=(z*J.diff(z)+6*J)*Den-z*J*Den.diff(z)
assert all(j%2==0 for i,j in Num.keys())
Ny=max(j//2 for i,j in Num.keys()); Nb=max(i for i,j in Num.keys())
bg=[]
for k in range(Ny+1):
 p1={}
 for (i,j),v in Num.items():
  j//=2
  if j<=k:p1[i]=p1.get(i,QQ.zero)+v*QQ(int(S.binomial(k,j)),int(S.binomial(Ny,j)))
 bg.append(p1)
from math import comb
def shifted(pol,a):
 return [sum((v*comb(i,j)*a**(i-j) for i,v in pol.items() if i>=j),QQ.zero) for j in range(max(pol)+1)]
ords=[shifted(w,16) for w in bg]
print('derivative polynomial degrees',Nb,Ny,'negative shifted power rows',sum(any(c<0 for c in w) for w in ords),flush=True)
if any(any(c<0 for c in w) for w in ords):
 cert=[]
 for w in ords:
  n=len(w)-1
  bw=[sum((w[j]*16**j*QQ(comb(i,j),comb(n,j)) for j in range(i+1)),QQ.zero) for i in range(n+1)]
  cert.append(min(bw)>0)
 print('strict Bernstein rows on [16,32]',sum(cert),'of',Ny+1,flush=True)

assert N==13 and D==54 and all(v==1 for v in lv)
for w in pols:
 assert sum(c*16**i for i,c in w.items())<0
 assert sum(c*32**i for i,c in w.items())>0
assert (Nb,Ny)==(113,27)
assert all(min(w)>=0 and w[0]>0 for w in ords)
assert S.factor(lead+3*(S.Symbol('u')-9)**4*(S.Symbol('u')**2-4*S.Symbol('u')-93)/286)==0
print('unique simple actual sign transition between 16 and 32; strict normalized monotonicity above 16')
