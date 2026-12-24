
import sympy as S
from functools import lru_cache
from itertools import combinations
from htk.graph import Graph
x=S.symbols('s')
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
C=S.Matrix(Graph(8,E).cycle_matrix()); AA=iter([4,9,1,3,5,1]); BB=iter([1,8,8,1,9,1]); T=[x*next(AA) if (0 in e or 7 in e) else next(BB) for e in E[:-1]]
M=C[:,:-1]*S.diag(*T)*C[:,:-1].T
U=S.factor(M.det()); Ad=(M.inv(method='DM')*U).applyfunc(S.cancel); c=C[:,-1]; K=S.factor((c.T*Ad*c)[0])
print('U,K',U,K,flush=True)
R={(0,4),(1,5),(3,5),(0,6),(2,6),(1,7)}
g=S.Matrix([int(e in R)*1000 if e!=(3,4) else 1 for e in E])
d=C[:,:-1]*S.diag(*T)*g[:-1,:]
v=(C.T*Ad*c).applyfunc(S.expand); Kn=(C.T*Ad*C).applyfunc(S.expand); yn=(U*g-C.T*Ad*d).applyfunc(S.expand)
P=S.Poly
def pc(A,B):
 out=[P(0,x) for i in range(len(A)+len(B)-1)]
 for i,u in enumerate(A):
  for j,v in enumerate(B):out[i+j]+=u*v
 return out
H=[[P(yn[i],x),P(-yn[-1]*v[i],x)] for i in range(12)]
Kpoly=[[[P(Kn[i,j],x),P(-v[i]*v[j],x)] for j in range(12)] for i in range(12)]
@lru_cache(None)
def haf(I):
 if not I:return [P(1,x)]
 a,*J=I; out=[P(0,x) for _ in range(len(I)//2+1)]
 for i,b in enumerate(J):
  Q=pc(Kpoly[a][b],haf(tuple(J[:i]+J[i+1:])))
  out=[a+b for a,b in zip(out,Q)]
 return out
Z=[P(0,x) for _ in range(10)]
for I in combinations(range(12),6):
 J=tuple(j for j in range(12) if j not in I)
 a=C[:,I].det();b=C[:,J].det()
 if not a*b:continue
 v0=haf(I)
 for j in J:v0=pc(v0,H[j])
 sign=(-1)**sum(i>j for i in I for j in J)*a*b
 Z=[a+sign*b for a,b in zip(Z,v0)]
print('nonzero z coefficients',[(j,v.degree()) for j,v in enumerate(Z) if v],flush=True)
assert [j for j,v in enumerate(Z) if v]==list(range(1,6))
eta=[]
for j in range(1,6):
 B=S.factorial(j-1)/S.prod(S.Rational(3,2)+i for i in range(j))
 F=S.cancel(x**5*Z[j].as_expr()*B/K**j)
 eta.append(F)
 
D=S.factor(sum(eta))
R=S.factor(D/x**21); print('R factored',R,flush=True)
num,den=S.fraction(R); Pnew=S.Poly(num,x);print('signs',[(m,S.sign(v)) for m,v in Pnew.terms()], 'den',den,flush=True)


from fractions import Fraction as F
from math import comb,isqrt
Q=169125*x*x+619172*x+251158
L=108035*x+54946
Npoly=S.Poly(S.cancel(R*693*L**5/(51200*x*Q**5)),x)
assert Npoly.degree()==12 and all(z>0 for z in Npoly.all_coeffs())
PC=[0]*15
for (k,),v in Npoly.terms():
 for j in range(14-k):PC[k+1+j]+=int(v)*comb(13-k,j)*(-1)**j
PC=[F(v,k+1) for k,v in enumerate(PC)]
def integral(x):
 b=F(0)
 for v in reversed(PC):b=b*x+v
 return b*x
def qq(t):return 169125*t*t+619172*t*(1-t)+251158*(1-t)**2
def ll(t):return 108035*t+54946*(1-t)
v=F(619172-2*251158,2*(619172-169125-251158))
def bound(q,l,side):
 scale=10**30
 sq=isqrt((q.numerator*scale**2)//q.denominator)
 return F(scale,sq+(side<0))/q**5/l**5
lo=hi=F(0);B0=2048
for i in range(B0):
 l,u=F(i,B0),F(i+1,B0);q0,q1=qq(l),qq(u)
 qmin=min(q0,q1);qmax=max(q0,q1,qq(v) if l<v<u else q0)
 wt=integral(u)-integral(l);assert wt>0
 lo+=wt*bound(qmax,ll(u),-1);hi+=wt*bound(qmin,ll(l),1)
fac=F(51200,693*8*10**18)
lo*=fac;hi*=fac
assert F(703,10**17)<lo<hi<F(707,10**17)
print('CERT negative in',[-float(hi),-float(lo)])

