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



y,b,r,h,c=S.symbols('y b r h c')
def mat(rates):
 return sum((v*v.T*l for v,l in zip(B,rates)),S.zeros(4))
M=mat([2+h,r,2-h,0,1+y,1-y,c,1])
Mr=mat([2-h,r,2+h,c,1-y,1+y,0,1])
det=S.Poly(M.det(),r,c)
TC=det.coeff_monomial(r**0*c); UC=det.coeff_monomial(r*c)
assert S.expand(Mr.det()-M.det())==0

Z=S.Poly(0,y,h,r);ON=S.Poly(1,y,h,r)
to=lambda x:S.Poly(x,y,h,r)
def product(A,B):return (A[0]*B[0],A[0]*B[1]+A[1]*B[0])
def mulmany(args):
 A=(ON,Z)
 for B in args:A=product(A,B)
 return A
def add(A):return tuple(sum(a[i] for a in A) for i in range(2))
def scale(A,x):return tuple(v*x for v in A)
def evalM(M,F,G):
 adj=M.adjugate().applyfunc(S.expand)
 mats=[adj.applyfunc(lambda x:x.coeff(c,1-i)) for i in range(2)]
 pq=tuple(to((F.T*N*G)[0]) for N in mats)
 qa=[tuple(to(N[i,0]) for N in mats) for i in range(4)]+[tuple(to((G.T*N[:,0])[0]) for N in mats)]
 pa=[tuple(to((N*F)[i]) for N in mats) for i in range(4)]+[pq]
 top={(i,j):tuple(to(N[i,j]) for N in mats) for i in range(4) for j in range(4)}
 out=[]
 for ex,c0 in P.terms():
  if any(ex[i] for i in (0,2,4,6)):continue
  a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]+[4]
  u0=[i for i in range(4) for _ in range(ex[8+i])]
  f=add([product(top[u0[0],u0[i]],top[u0[j],u0[k]]) for i,j,k in [(1,2,3),(2,1,3),(3,1,2)]])
  g=add([mulmany([pa[i]]+[qa[j] for kk,j in enumerate(a2) if kk!=ll]) for ll,i in enumerate(a2)])
  out.append(scale(mulmany([f,g,pq]),c0*S.Rational(3,2)))
 return add(out)
Pall=add([evalM(M,p,q),scale(evalM(M,q,p),-1),evalM(Mr,p,q),scale(evalM(Mr,q,p),-1)])
assert Pall[0].is_zero

P0=Pall[1]
assert P0.degree(r)<=6
print("leading raw terms",len(P0.terms()),flush=True)
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
RR,H,Y=ring('H,Y',QQ)
conv=lambda x:RR.from_expr(x.subs({h:H.as_expr(),y:Y.as_expr()}))
Tp=conv(TC);Tm=conv(TC.subs(y,-y)); Up=conv(UC)
beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
hm=[S.Poly(sum(v*y**i*h**j for (i,j,m),v in P0.terms() if m==n),y,h) for n in range(7)]
A=sum((conv(X.as_expr())*QQ.convert(beta(m))*Tp**m*Up**(6-m) for m,X in enumerate(hm)),RR.zero)*Tm**7
J=A+RR.from_dict({(i,j):(-1)**j*v for (i,j),v in A.items()})
DD=Up**6*Tp**7*Tm**7
R,H1,Z1=ring('H1,Z1',QQ)
assert all(j%2==0 for X in (J,DD) for i,j in X)
JB=R.from_dict({(i,j//2):v for (i,j),v in J.items()});DB=R.from_dict({(i,j//2):v for (i,j),v in DD.items()})
W=JB.diff(R.gens[0])*DB-JB*DB.diff(R.gens[0])
def Bcheck(W,a,z,N=None):
 D=max(i for i,j in W.keys());N=max(j for i,j in W.keys()) if N is None else N
 out=[]
 for k in range(N+1):
  co={}
  for (i,j),c in W.items():
   if j<=k:co[i]=co.get(i,QQ.zero)+c*QQ(comb(k,j),comb(N,j))
  aff=[sum((c*comb(i,j)*a**(i-j)*(z-a)**j for i,c in co.items() if i>=j),QQ.zero) for j in range(D+1)]
  bc=[sum((aff[j]*QQ(comb(i,j),comb(D,j)) for j in range(i+1)),QQ.zero) for i in range(D+1)]
  out+=bc
 return len(out),sum(v>0 for v in out),sum(v<0 for v in out)
assert Bcheck(W,QQ(-1,2),QQ(1,2))==(2100,2100,0)
for a,b0 in [(-4,-3),(-3,-2),(-2,-1),(-1,0),(0,1),(1,2),(2,3),(3,4)]:print("piece",a,b0,Bcheck(W,QQ(a,8),QQ(b0,8)),flush=True)

Tlead=TC;Ulead=UC
def sig(h0,K=80):
 tt=S.Poly(Tlead.subs(h,h0),y);UU=Ulead.subs(h,h0); A=tt.nth(0);zz=S.Poly(tt.as_expr()/A-1,y);d=sum(abs(v) for v in zz.all_coeffs())
 assert A>0 and UU>0 and 0<d<1
 av=[S.Poly(x.as_expr().subs(h,h0),y) for x in hm]
 cc=[beta(m)/UU**m/A**(7-m) for m in range(7)]
 mom=[S.Integer(1)/8]
 for j in range(1,K+12):mom.append(mom[-1]*(2*j-1)/(2*j+2))
 zp=S.Poly(1,y); val=0
 for j in range(K+1):
  w=sum(((-1)**j*S.binomial(6-m+j,j)*cc[m]*av[m] for m in range(7)),S.Poly(0,y))*zp
  val+=sum(v*mom[k//2] for (k,),v in w.terms() if not k%2)
  zp*=zz
 err=0
 for m in range(7):
  n=7-m;rho=d*S.Rational(n+K+1,K+2);assert rho<1
  err+=abs(cc[m])*sum(abs(v) for v in av[m].all_coeffs())/8*S.binomial(n+K,K+1)*d**(K+1)/(1-rho)
 sign=1 if val>err else -1 if val< -err else 0
 print(h0,sign,S.N(val,7),S.N(err,5),flush=True)
 return sign
assert sig(S.Rational(2,5))==-1
assert sig(S.Rational(9,20))==1
lo=S.Rational(2,5);hi=S.Rational(9,20)
for j in range(13):
 mid=(lo+hi)/2
 v=sig(mid);assert v
 if v<0:lo=mid
 else:hi=mid
assert (lo,hi)==(S.Rational(71737,163840),S.Rational(35869,81920))
print("corner isolator",lo,hi,flush=True)

