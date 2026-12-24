import sympy as s
from functools import lru_cache
x,h,k=s.symbols('M h k')
hh,kk=s.Integer(16),s.Integer(5); d=(1,2,3)
ps=lambda f:s.Poly(f,x,domain=s.QQ)
g=[]
for i in range(3):
 j,l=[z for z in range(3) if z!=i]
 g.append((k-d[j]-d[l])+(h+d[j]*d[l])*x-k*h*x*x)
f=s.Poly(s.prod(g),x).as_expr()
S=h*x*x-1
g6=s.Poly(f,x).nth(6);g5=s.Poly(f,x).nth(5);g4=s.Poly(f,x).nth(4)
r3=-g5/(2*g6);r4=3*g5**2/(8*g6**2)-g4/(2*g6)
base=[1,x,x*x,x**3,x**4,1/S,x/S]
bs=[s.cancel(t*S*S) for t in base]
cpp=lambda u:ps(s.cancel(u.subs({h:hh,k:kk})))
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def mul(a,b):return (a[0]*b[0],a[0]*b[1]+a[1]*b[0])
def sc(a,c):return tuple(c*i for i in a)
def diff(a):return tuple(i.diff() for i in a)
def div(a,b):
 q0,r0=a[0].div(b[0]);q1,r1=(a[1]-q0*b[1]).div(b[0])
 return (q0,q1),(r0,r1)
def exq(a,b):
 q,r=div(a,b);assert not r[0] and not r[1]
 return q
def rem(a,b):return div(a,b)[1]
def inv(a,b):
 a0=s.invert(a[0],b[0]);q=(a[0]*a0-1).exquo(b[0])
 return a0,((q*b[1]-a[1]*a0)*a0).rem(b[0])
def jet(z,eta):return cpp(z),cpp(s.diff(z,eta)) if eta is not None else ps(0)
def pairterm(a,b):return add(mul(diff(a),b),sc(mul(a,diff(b)),s.Rational(1,2)))
def tocoords(P,H,eta):
 return [[P[i].nth(j) for j in range(5)]+[H[i].nth(0),H[i].nth(1)] for i in range(2)]
@lru_cache(None)
def conn(t,eta):
 F=jet(f,eta);Su=jet(S,eta);F_t=jet(s.diff(f,t),eta); S_t=jet(s.diff(S,t),eta)
 S2=mul(Su,Su); Fp=diff(F); Sp=diff(Su)
 iS2=inv(S2,F); iFp=inv(Fp,F); iFSp=inv(mul(F,Sp),Su)
 rows=[[],[]]
 for b in bs:
  Bj=jet(b,eta); Bj_t=jet(s.diff(b,t),eta)
  # N = f S² ∂_t(basis) − ½ f_t S² basis.
  N=sub(mul(F,sub(Bj_t,sc(mul(exq(Bj,Su),S_t),2))),sc(mul(Bj,F_t),s.Rational(1,2)))
  # Remove branch rational pole by d(U/Y).
  U=sc(rem(mul(mul(rem(mul(N,iS2),F),iFp), (ps(1),ps(0))),F),-2)
  N1=exq(sub(N,mul(sub(mul(diff(U),F),sc(mul(U,Fp),s.Rational(1,2))),S2)),F)
  # Remove double ordinary poles by d(VY/S).
  V=sc(rem(mul(N1,iFSp),Su),-1)
  N2=exq(sub(N1,sub(mul(pairterm(V,F),Su),mul(mul(V,F),Sp))),Su)
  P,H=div(N2,Su)
  assert P[0].degree()<=4 and P[1].degree()<=4
  cs=tocoords(P,H,eta)
  for i in range(2):rows[i].append(cs[i])
 return tuple(s.Matrix(r) for r in rows)
w=s.sqrt(h); ms=[1/w,-1/w]
T=s.Matrix([[0,0,0],[0,0,0],[-1,0,0],[-r3,0,0],[-r4,0,0],[0,1/(2*w),-1/(2*w)],[0,1/(2*h),1/(2*h)]])
for kk in (s.Integer(5),s.Integer(4),s.Rational(5,2)):
 conn.cache_clear()
 Gh,Ghk=conn(h,k);Gk,Gkh=conn(k,h)
 assert Ghk+Gh*Gk==Gkh+Gk*Gh
 print('flat mixed derivatives at k=',kk,'PASS')
 for t,G in [(h,Gh),(k,Gk)]:
  ell=s.diag(s.cancel(-s.diff(g6,t)/(2*g6)),*[s.cancel(-s.diff(f.subs(x,m),t)/(2*f.subs(x,m))) for m in ms])
  lhs=(T.diff(t)+T*ell).subs({h:hh,k:kk})
  assert lhs==G*T.subs({h:hh,k:kk})
  print('moving residue transport:',t,'PASS')
 if kk==5:
  print('G_h at k=5',Gh); print('G_k at k=5',Gk)


