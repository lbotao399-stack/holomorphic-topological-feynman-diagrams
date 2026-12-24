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

def sample(rates):
 r=S.symbols('r',nonnegative=True); v=B[1]; T=sum((b*b.T*c for j,(b,c) in enumerate(zip(B,rates)) if j!=1),S.zeros(4)); G=T.inv()
 a=(v.T*G*v)[0]; den=1+a*r; Nmat=G*den-r*(G*v)*(G*v).T
 assert (T+r*v*v.T)*Nmat==S.eye(4)*den or ((T+r*v*v.T)*Nmat-S.eye(4)*den).applyfunc(S.expand)==S.zeros(4)
 Npq=(p.T*Nmat*q)[0]
 N1=[Nmat[i,0] for i in range(4)]+[(q.T*Nmat[:,0])[0]]
 Np=[(Nmat*p)[i] for i in range(4)]+[(q.T*Nmat*p)[0]]
 ans=0
 for ex,c in P.terms():
  a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
  a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
  u=[i for i in range(4) for _ in range(ex[8+i])]
  if a1:continue
  a2.append(4)
  top=(Nmat[u[0],u[1]]*Nmat[u[2],u[3]]+Nmat[u[0],u[2]]*Nmat[u[1],u[3]]+Nmat[u[0],u[3]]*Nmat[u[1],u[2]])/4
  ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
  ans+=c*top*ho*Npq
 poly=S.Poly(S.expand(ans),r)
 assert poly.degree()<=6
 beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
 inner=S.simplify(sum(c*a**(-S.Rational(5,2)-m)*beta(m) for (m,),c in poly.terms()))
 
 return tuple(S.expand(poly.nth(m)*T.det()**7) for m in range(7))

def sample_swap(rates):
 r=S.symbols('r',nonnegative=True); v=B[1]; T=sum((b*b.T*c for j,(b,c) in enumerate(zip(B,rates)) if j!=1),S.zeros(4)); G=T.inv()
 a=(v.T*G*v)[0]; den=1+a*r; Nmat=G*den-r*(G*v)*(G*v).T
 assert (T+r*v*v.T)*Nmat==S.eye(4)*den or ((T+r*v*v.T)*Nmat-S.eye(4)*den).applyfunc(S.expand)==S.zeros(4)
 Npq=(p.T*Nmat*q)[0]
 N1=[Nmat[i,0] for i in range(4)]+[(p.T*Nmat[:,0])[0]]
 Np=[(Nmat*q)[i] for i in range(4)]+[(q.T*Nmat*p)[0]]
 ans=0
 for ex,c in P.terms():
  a1=[i//2 for i in range(0,8,2) for _ in range(ex[i])]
  a2=[i//2 for i in range(1,8,2) for _ in range(ex[i])]
  u=[i for i in range(4) for _ in range(ex[8+i])]
  if a1:continue
  a2.append(4)
  top=(Nmat[u[0],u[1]]*Nmat[u[2],u[3]]+Nmat[u[0],u[2]]*Nmat[u[1],u[3]]+Nmat[u[0],u[3]]*Nmat[u[1],u[2]])/4
  ho=6*sum(Np[i]*S.prod(N1[j] for k,j in enumerate(a2) if k!=l) for l,i in enumerate(a2))
  ans+=c*top*ho*Npq
 poly=S.Poly(S.expand(ans),r)
 assert poly.degree()<=6
 beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
 inner=S.simplify(sum(c*a**(-S.Rational(5,2)-m)*beta(m) for (m,),c in poly.terms()))
 
 return tuple(S.expand(poly.nth(m)*T.det()**7) for m in range(7))



from math import isqrt, comb
from fractions import Fraction as F
y,r=S.symbols('y r')
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
def cert(p0,q0,t0,c0):
 M=sum((b*b.T*c for b,c in zip(B,[p0,r,q0,t0,1+y,1-y,c0,1])),S.zeros(4))
 dt=S.Poly(M.det(),r);T=S.Poly(dt.nth(0),y);U=dt.nth(1)
 assert T.degree()==2 and U>0 and T.nth(2)<0
 # Independent exact covariance from the determinant lemma; two crossed angular channels and reflected source.
 tab=[]
 for j in range(15):
  yy=S.Rational(j-7,8)
  rates=[p0,1,q0,t0,1+yy,1-yy,c0,1]
  rev=[q0,1,p0,c0,1-yy,1+yy,t0,1]
  vals=[sample(rates),sample_swap(rates),sample(rev),sample_swap(rev)]
  tab.append((yy,tuple(vals[0][m]-vals[1][m]+vals[2][m]-vals[3][m] for m in range(7))))
 Ap=[S.Poly(S.interpolate([(yy,v[m]) for yy,v in tab],y),y) for m in range(7)]
 for yy in [S.Rational(19,23),S.Rational(-7,9)]:
  aa=[p0,1,q0,t0,1+yy,1-yy,c0,1];ar=[q0,1,p0,c0,1-yy,1+yy,t0,1]
  raw=[sample(aa),sample_swap(aa),sample(ar),sample_swap(ar)]
  assert all(Ap[m].eval(yy)==raw[0][m]-raw[1][m]+raw[2][m]-raw[3][m] for m in range(7))
 beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
 Tq=T.as_expr()
 numerator=sum((A.as_expr()*beta(m)*Tq**m/U**m for m,A in enumerate(Ap)),S.Integer(0))
 # No floating-point operations determine the sign.
 d=T.nth(1)**2-4*T.nth(0)*T.nth(2); assert d>0
 l=T.nth(2); K=QQ.algebraic_field(S.sqrt(d)); R,Y=ring('Y',K)
 N=R.from_expr(numerator.subs(y,Y.as_expr())); D=R.from_expr(Tq.subs(y,Y.as_expr()))**7
 Q,E=N.div(D)
 assert E.degree()<14
 knots=[K.from_sympy((-T.nth(1)+sg*S.sqrt(d))/2/l) for sg in [-1,1]]
 assert all(v is not None for v in knots)
 # For exact quadratic field elements use rational pair form in sqrt(d).
 def rat(a):
  assert K.ext.as_expr()==S.sqrt(d)
  arr=a.to_list(); arr=[QQ.zero]*(2-len(arr))+arr
  return F(arr[1].numerator,arr[1].denominator),F(arr[0].numerator,arr[0].denominator)
 def sqi(qlo,qhi=None):
  if qhi is None:qhi=qlo
  D=10**80
  lo=isqrt(qlo.numerator*D**2//qlo.denominator)
  hi=isqrt(qhi.numerator*D**2//qhi.denominator)+1
  return F(lo,D),F(hi,D)
 dl,dh=sqi(F(int(d.p),int(d.q)))
 def en(a):
  x,z=rat(a);return x+min(z*dl,z*dh),x+max(z*dl,z*dh)
 def evaluate(X,xi,k):
  return sum((c*K.convert(comb(j,k))*xi**(j-k) for (j,),c in X.items() if j>=k),K.zero)
 rational=sum((v*K.convert(QQ(comb(j,j//2), 2*4**(j//2)*(j//2+1))) for (j,),v in Q.items() if j%2==0),K.zero)
 rr=[]; proof=R.zero
 denominator=L=K.from_sympy(l)**7
 for i,alpha in enumerate(knots):
  b=knots[1-i];ad=alpha**2-K.one
  assert en(ad)[0]>0
  sign=1 if en(alpha)[0]>1 else -1
  assert (en(alpha)[0]>1 if sign==1 else en(alpha)[1]<-1)
  F7=[evaluate(E,alpha,k) for k in range(7)]
  c0=[]
  for k in range(7):
   val=K.zero
   for j in range(k+1):val+=F7[k-j]*K.convert(comb(6+j,j))/denominator/(b-alpha)**(7+j)
   c0.append((-1)**k*val)
  for j,v in enumerate(c0):
   part,rem=D.div((R.ground_new(alpha)-Y)**(7-j))
   assert not rem
   proof+=part*v
  U7=[K.one]
  for j in range(1,7):
   v=(2*alpha/ad if j==1 else K.one/ad if j==2 else K.zero)
   U7.append((v-sum((U7[i]*U7[j-i] for i in range(1,j)),K.zero))/2)
  r0=K.zero
  for j,c0j in enumerate(c0, start=0):
   n=6-j
   rational+=c0j*(-1)**n*(alpha if n==0 else K.one if n==1 else K.zero)
   r0+=c0j*(-1)**n*(-sign)*U7[n]
  rr.append((r0,ad))
 assert proof==E
 lo,hi=en(rational)
 for a,d0 in rr:
  al,ah=en(a); l0,h0=sqi(*en(d0)); vv=[p*q for p in (al,ah) for q in (l0,h0)]
  lo+=min(vv);hi+=max(vv)
 print("exact finite shape sign enclosure",float(lo),float(hi),flush=True)
 return lo,hi

for data,lower,upper in [
 (("399/200","1/200","1/10000","1/1000"),F(3036,10**6),F(3037,10**6)),
 (("1999/1000","1/1000","1/10000","1/10000"),F(30818,10**5),F(30819,10**5)),
]:
 shape=tuple(map(S.Rational,data))
 lo,hi=cert(*shape)
 assert 0<lower<lo<=hi<upper
 print("certified",data,lower,upper,flush=True)
