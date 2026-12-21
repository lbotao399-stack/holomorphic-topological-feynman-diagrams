
import sympy as s
from itertools import combinations
from functools import lru_cache
x,y,h=s.symbols('x y h'); K=s.QQ.frac_field(h); hh=K.gens[0]
PP=lambda q:s.Poly(q,x,domain=K)
d=(1,2,3); A=PP((x-d[0])*(x-d[1])); P=PP(s.prod(x-ai for ai in d)); D=PP(x*x-h); f=P*D
ld=s.invert(P*D.diff(),D)
@lru_cache(None)
def reduce(N,m):
 for j in range(m,0,-1):
  V=((N*ld).rem(D)).mul_ground(1/(s.Rational(1,2)-j))
  N=(N-((V.diff()*D+(V*D.diff()).mul_ground(s.Rational(1,2)-j))*P+(V*D*P.diff()).mul_ground(s.Rational(1,2)))).exquo(D)
 while N.degree()>3:
  B=PP(x**(N.degree()-4)); r=B.diff()*f+(B*f.diff()).mul_ground(s.Rational(1,2))
  N-=r.mul_ground(N.LC()/r.LC())
 return [K.from_sympy(N.nth(j)) for j in range(4)]
G=[reduce(PP(x**j/2),1) for j in range(4)]
pairs=list(combinations(range(4),2)); S=[[K.zero]*6 for i in range(6)]
for a,(i,j) in enumerate(pairs):
 for c in range(4):
  for l,r,v in [(c,j,G[i][c]),(i,c,G[j][c])]:
   if l!=r:S[a][pairs.index(tuple(sorted((l,r))))]+=v if l<r else -v
e1=sum(d);e2=sum(i*j for i,j in combinations(d,2));e3=s.prod(d)
T=(h+e2)*(x*y+h)-(h*e1+e3)*(x+y)
U=(h*e1+e3)*(x*y+h)-(h*h+h*e2)*(x+y)
dd=s.prod(h-ai**2 for ai in d)
Scl=-(h-d[0]**2)*(h-d[1]**2)*(h-d[2]**2)**2/(
 s.prod(d[0]-ai for ai in d[1:])*s.prod(d[1]-d[i] for i in [0,2]))
rows=[K.zero]*6
rv=lambda i,m:reduce(PP(x**i)*A,m)
for m,F in [(3,5*h*U*T*T/dd**2),(2,-U/dd-2*h*U*T/dd**2),(1,-h*U/(3*dd**2))]:
 for (a,b),coef in s.Poly(F,x,y).terms():
  va=rv(a,m);vb=rv(b+1,m)
  vc=rv(a+1,m);vd=rv(b,m)
  fac=K.from_sympy(s.cancel(Scl*coef))
  for i,(c,e) in enumerate(pairs):
   rows[i]+=fac*(va[c]*vb[e]-vc[c]*vd[e])
 print('assembled denominator order',m,flush=True)
print('row at h=16', [v.as_expr().subs(h,16) for v in rows],flush=True)
t=s.symbols('t')
Tser=s.series(s.prod(1-di*t*t for di in d)**s.Rational(-1,2)*(1-h*t**4)**s.Rational(-1,2),t,0,9).removeO()
forms=[s.expand(-2*t**(2-2*j)*Tser) for j in range(4)]
def prim(v):
 return s.expand(sum(term*t/(term.as_powers_dict().get(t,0)+1) for term in s.Add.make_args(v)))
J=[s.expand(prim(forms[i])*forms[j]).coeff(t,-1) for i,j in pairs]
print('J',J,flush=True)
assert all(s.cancel(s.diff(J[i],h)-sum(S[i][j].as_expr()*J[j] for j in range(6)))==0 for i in range(6))
Tate=s.factor(sum(v.as_expr()*p for v,p in zip(rows,J)))
print('Tate',Tate,flush=True)

A=s.zeros(4)
for (i,j),v in zip(pairs,J):A[i,j]=v;A[j,i]=-v
I=A.inv();ell=s.Matrix([[-I[i,j]/2 for i,j in pairs]])
SS=s.Matrix([[v.as_expr() for v in row] for row in S])
assert (ell.diff(h)+ell*SS).applyfunc(s.cancel)==s.zeros(1,6)
assert (ell*s.Matrix(J))[0]==1
V=[rows]
for i in range(6):V.append([V[-1][j].diff(hh)+sum(V[-1][a]*S[a][j] for a in range(6)) for j in range(6)])
from sympy.polys.matrices import DomainMatrix
def dm(A):return DomainMatrix.from_Matrix(A).convert_to(K)
VV=dm(s.Matrix([[v.as_expr() for v in row] for row in V[:6]]))
VVinv=VV.inv()
B=dm(ell).matmul(VVinv).to_Matrix().applyfunc(s.factor)
print('B5',B[5],flush=True)
L=dm(s.Matrix([[v.as_expr() for v in V[6]]])).matmul(VVinv).to_Matrix()
co=[-v for v in L]+[s.Integer(1)]
u=B[5]
# Backward Green-coefficient identity: b_{j-1}=c_j*u-b_j' for j>=1.
for j in range(1,6):assert s.cancel(B[j-1]-co[j]*u+s.diff(B[j],h))==0
assert s.cancel(s.diff(B[0],h)-co[0]*u)==0
print('B degrees',[(s.degree(s.fraction(v)[0],h),s.degree(s.fraction(v)[1],h)) for v in B])


assert s.cancel(Tate+(h-5)/(2*h))==0
