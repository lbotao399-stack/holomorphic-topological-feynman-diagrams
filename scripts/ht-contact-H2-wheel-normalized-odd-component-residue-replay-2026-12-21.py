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


x,t,r=S.symbols('x t r')
M=sum((b*b.T*c for b,c in zip(B,[1,r,1,t,2*x,2*(1-x),1,1])),S.zeros(4))
Nmat=M.adjugate().applyfunc(S.expand)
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
 ans+=S.Poly(top,x,t,r)*S.Poly(ho,x,t,r)*S.Poly(c*Npq,x,t,r)
print('terms',len(ans.terms()),flush=True)
A=[S.Poly(sum(c*x**i*t**j for (i,j,k),c in ans.terms() if k==m),x,t) for m in range(7)]
assert ans.degree(r)==6
U=11*t+13
T=-(12*t+20)*x*x+(10*t+22)*x+8*t+5
beta=lambda m:S.factorial(6-m)/S.rf(S.Rational(5,2)+m,7-m)
w=S.symbols('w')
f=S.solve(T,t)[0].subs(x,w);U0=S.factor(U.subs(t,f))
w0=S.solve(S.numer(U0),w)[0]; print('f',f,'U',U0,'w0',w0,flush=True)

from fractions import Fraction as Q
K=17
def add(a,b):return [a[j]+b[j] for j in range(K+1)]
def mul(a,b):return [sum((a[i]*b[j-i] for i in range(j+1)),Q(0)) for j in range(K+1)]
def scale(a,v):return [x*v for x in a]
def one(x=1):return [Q(x)]+[Q(0)]*K
def qdiv(a,b):
 out=[]
 for j in range(K+1):out.append((a[j]-sum((b[i]*out[j-i] for i in range(1,j+1)),Q(0)))/b[0])
 return out
def power(a,n):
 if n<0:return power(qdiv(one(),a),-n)
 out=one()
 for j in range(n):out=mul(out,a)
 return out
def jet(expr,extra=0):
 nn,dd=[S.Poly(e,w) for e in S.cancel(expr).as_numer_denom()]
 coeff=lambda p:[Q(int(c.p),int(c.q)) for c in (p.diff((w,j)).eval(w0)/S.factorial(j) for j in range(K+1))]
 return qdiv(coeff(nn),coeff(dd))
def ev(poly, xj, tj):
 xx=[power(xj,j) for j in range(poly.degree(x)+1)];tt=[power(tj,j) for j in range(poly.degree(t)+1)]
 out=one(0)
 for (i,j),c in poly.terms():out=add(out,scale(mul(xx[i],tt[j]),Q(int(c.p),int(c.q))))
 return out
H=w*(w-1)
b=-(12*t+20).subs(t,f)
D=S.factor(T.diff(x).subs({x:w,t:f},simultaneous=True))
V=jet(U0/(w-w0)**2); Dj=jet(D/(w-w0))
bd=jet(-b); hj=jet(H)
tv=jet(f); wv=jet(w)
fr=jet(f.diff(w)/(w-w0))
rad=jet(H*f/(U0/(w-w0)**2))
sqrt=[Q(1)]
for j in range(1,K+1):sqrt.append((rad[j]/rad[0]-sum((sqrt[i]*sqrt[j-i] for i in range(1,j)),Q(0)))/2)
# prefactor s(w)*sqrt(f)/sqrt(U0)*U0^-2*f'(w) = (w-w0)^-4 * fr * V^-2 * sqrt(rad)
P0=mul(mul(fr,power(V,-2)),sqrt)
FA=[]
aa=jet((2*w-1)/H); bb=jet(1/H)
for l in range(7):
 v=one(0)
 for k in range((l+1)//2,l+1):
  c=S.binomial(S.Rational(1,2),k)*S.binomial(k,l-k)
  v=add(v,scale(mul(power(aa,2*k-l),power(bb,l-k)),Q(int(c.p),int(c.q))))
 FA.append(v)
res=Q(0)
for m,am in enumerate(A):
 n=7-m; BETA=beta(m); bv=Q(int(BETA.p),int(BETA.q))
 for i in range(n):
  amm=ev(S.Poly(am.as_expr().diff(x,i)/S.factorial(i),x,t),wv,tv)
  for j in range(n-i):
   pp=mul(mul(amm,FA[n-1-i-j]),mul(power(bd,j),power(Dj,-n-j)))
   total=mul(mul(pp,power(V,-m)),P0)
   wanted=4+2*m+n+j-1
   res+=bv*int(S.binomial(n+j-1,j))*total[wanted]
print('normalized residue',res,'times sqrt',rad[0],flush=True)

assert (w0,rad[0],res)==(S.Rational(7,8),Q(1001,65536),Q(1257512033201539843050419,911103605480100027899904))
