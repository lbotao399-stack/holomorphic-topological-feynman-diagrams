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



y,t,r,g=S.symbols('y t r g') # t denotes b in this one-parameter specialization
M=sum((b*b.T*c for b,c in zip(B,[t,r,t,0,1+y,1-y,g,1])),S.zeros(4))
MR=sum((b*b.T*c for b,c in zip(B,[t,r,t,g,1-y,1+y,0,1])),S.zeros(4))
dpol=S.Poly(M.det(),r);T=dpol.nth(0);U=dpol.nth(1)
assert S.expand(MR.det()-M.det())==0
print('T,U',S.factor(T),S.factor(U),flush=True)
def evalraw(M):
 N=M.adjugate().applyfunc(S.expand)
 def raw_angle(Pp,Pq):
  Npq=(Pp.T*N*Pq)[0]
  N1=[N[i,0] for i in range(4)]+[(Pq.T*N[:,0])[0]]
  Np=[(N*Pp)[i] for i in range(4)]+[(Pq.T*N*Pp)[0]]
  tmp=S.Poly(0,y,t,r,g)
  for ex,c in P.terms():
   a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
   a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
   u=[i for i in range(4) for _ in range(ex[8+i])]
   if a1:continue
   a2.append(4)
   top=(N[u[0],u[1]]*N[u[2],u[3]]+N[u[0],u[2]]*N[u[1],u[3]]+N[u[0],u[3]]*N[u[1],u[2]])/4
   ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
   tmp+=S.Poly(top,y,t,r,g)*S.Poly(ho,y,t,r,g)*S.Poly(c*Npq,y,t,r,g)
  return tmp
 return raw_angle(p,q)-raw_angle(q,p)
P0=evalraw(M)+evalraw(MR)
assert P0.degree(r)<=6
print('raw terms',len(P0.terms()),flush=True)

beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
RR,z,Y,G=ring('z,Y,G',QQ)
conv=lambda q:RR.from_expr(q.subs({t:z.as_expr(),y:Y.as_expr(),g:G.as_expr()}))
Tm=conv(T.subs(y,-y));Tp=conv(T);Up=conv(U)
plus=RR.zero;minus=RR.zero
for m in range(7):
 Hm=sum(c*y**i*t**j*g**l for (i,j,k,l),c in P0.terms() if k==m)
 plus+=conv(Hm)*QQ.convert(beta(m))*Tp**m*Up**(6-m)
 minus+=conv(Hm.subs(y,-y))*QQ.convert(beta(m))*Tm**m*Up**(6-m)
J=plus*Tm**7+minus*Tp**7
assert all(j%2==0 for i,j,l in J.keys())
N=max(j//2 for i,j,l in J.keys()); D=max(i for i,j,l in J.keys())


L=max(l for i,j,l in J.keys())
NY=max(j//2 for i,j,l in J.keys() if l==L)
Ls={}
for (i,j,l),v in J.items():
 if l==L: Ls[i,j//2]=v
print('leading c degree',L,'u-degree',NY,flush=True)
rows=[]
for k in range(NY+1):
 pp={}
 for (i,j),v in Ls.items():
  if j<=k:pp[i]=pp.get(i,QQ.zero)+v*QQ(int(S.binomial(k,j)),int(S.binomial(NY,j)))
 rows.append(pp)

bb,zz=S.symbols('bb zz')
leadS=sum(S.Rational(v.numerator,v.denominator)*bb**i*zz**j for (i,j),v in Ls.items())
print('leading J factor',S.factor(leadS),flush=True)
from math import comb
varcount=[]
for row in rows:
 sig=[S.sign(v0.numerator) for i,v0 in sorted(row.items(),reverse=True) if v0]
 varcount.append(sum(a!=b for a,b in zip(sig,sig[1:])))
print('leading row Descartes',varcount,flush=True)
for v0 in [QQ(2),QQ(9,4),QQ(5,2),QQ(11,4),QQ(3)]:
 sgn=[sum(a*v0**i for i,a in xx.items()) for xx in rows]
 print(v0,sum(a>0 for a in sgn),sum(a<0 for a in sgn),flush=True)
# leading denominator and derivative of b^alpha normalization.
DD=Up**6*Tp**7*Tm**7
LD=max(l for i,j,l in DD)
print('DD max',LD,flush=True)
RR2,B0,Z0=ring('B0,Z0',QQ)
JB=RR2.from_dict(Ls)
DB=RR2.from_dict({(i,j//2):c for (i,j,l),c in DD.items() if l==LD})

XX=bb; U0=XX**2+4*XX+2; aa=(XX+1)**2; cc=(2*XX+1)**2
P4=S.Poly(S.cancel(-24024*leadS/(U0**2*(aa-zz)**5*(cc-aa*zz)**4)),zz)
assert P4.degree()==4
assert S.cancel(sum(S.Rational(v0.numerator,v0.denominator)*bb**i*zz**j for (i,j),v0 in DB.items())-U0**6*(aa-zz)**7*(cc-aa*zz)**7)==0
A0=aa; B0=cc/aa
f=P4.as_expr()
# exact expansion into poles (A0-z)^-j and (B0-z)^-j.
terms=[]
for a0,b0,n0,m0 in [(A0,B0,2,3),(B0,A0,3,2)]:
 G0=f/(b0-zz)**m0
 for k in range(n0):
  terms.append((a0,n0-k,S.factor((-1)**k*G0.diff(zz,k).subs(zz,a0)/S.factorial(k))))
AB=S.symbols('AB',positive=True)
rv=S.Integer(0);sv={A0:S.Integer(0),B0:S.Integer(0)}
jfac=S.Integer(1)
for a0,n0,c0 in terms:
 if n0==1:rv+=c0/4
 fpart=-S.Rational(1,4)
 for j in range(1,n0):
  fpart=S.factor(fpart.diff(AB)+fpart/(2*AB*(AB-1)))
 sv[a0]+=c0*((-1)**(n0-1)*fpart/S.factorial(n0-1)).subs(AB,a0)
scale=-1/(48048*aa**3*U0**4)
R=S.factor(scale*rv);Q1=S.factor(scale*sv[A0]/(XX+1));Q2=S.factor(scale*sv[B0]/(2*XX+1))
D1=XX*(XX+2);D2=XX*(3*XX+2)
print('exact radical rational parts completed',flush=True)
from math import isqrt
def signK(v0,q=10**28):
 r0=R.subs(XX,v0)
 lo=hi=r0
 for coeff,d0 in [(Q1,D1),(Q2,D2)]:
  c=coeff.subs(XX,v0);a=S.Rational(d0.subs(XX,v0));n=isqrt(int(a.p)*q*q//int(a.q))
  v,w=S.Rational(n,q),S.Rational(n+1,q)
  lo+=c*(v if c>=0 else w);hi+=c*(w if c>=0 else v)
 return (1 if lo>0 else (-1 if hi<0 else 0),lo,hi)
for v in [S.Rational(5,2),S.Rational(8,3),S.Rational(11,4)]:
 si,lo,hi=signK(v);print('actual leading K',v,si,S.N(lo,10),flush=True)
l0=S.Rational(2);h0=S.Rational(3)
for i in range(15):
 mid=(l0+h0)/2
 si,_,_=signK(mid);assert si
 if si==1:h0=mid
 else:l0=mid
print('tight exact b threshold',l0,h0,flush=True)
# pointwise monotonicity on [2,3] in exact Bernstein basis
W=JB.diff(RR2.gens[0])*DB-JB*DB.diff(RR2.gens[0])
NY=max(j for i,j in W.keys())
bad=0;strict=0
for k in range(NY+1):
 co={}
 for (i,j),c in W.items():
  if j<=k:co[i]=co.get(i,QQ.zero)+c*QQ(comb(k,j),comb(NY,j))
 n=max(co)
 aff=[sum((c*comb(i,j)*2**(i-j) for i,c in co.items() if i>=j),QQ.zero) for j in range(n+1)]
 bc0=[sum((aff[j]*QQ(comb(i,j),comb(n,j)) for j in range(i+1)),QQ.zero) for i in range(n+1)]
 assert min(bc0)>0
print('boundary monotonicity strictly positive',NY+1,flush=True)

assert varcount==[1]*14 and LD==20
assert all(sum(v*b0**i for i,v in row.items())*sg>0 for row in rows for b0,sg in [(QQ(9,4),-1),(QQ(3),1)])
assert (l0,h0)==(S.Rational(22461,8192),S.Rational(89845,32768))
assert signK(l0)[0]==-1 and signK(h0)[0]==1
