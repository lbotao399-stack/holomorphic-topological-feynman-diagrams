
import sympy as S
from functools import lru_cache
from itertools import combinations
from htk.graph import Graph
x=S.symbols('s')
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
C=S.Matrix(Graph(8,E).cycle_matrix()); T=[x if (0 in e or 7 in e) else 1 for e in E[:-1]]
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
 print('j',j,'radial weight',S.factor(F),flush=True)
D=S.factor(sum(eta))
print('total before U',D,flush=True)

P4=S.Poly(S.cancel(-77*D/(102829456126771200000*x**22*(x+1)**13)),x)
assert P4.all_coeffs()==[25759052259783919,182837103333135676,135956102146703514,182837103333135676,25759052259783919]
Bint=sum(coeff*S.factorial(k+1)*S.factorial(5-k)/S.factorial(7) for (k,),coeff in P4.terms())
val=S.radsimp(S.Rational(102829456126771200000,77*8*10**18)*108**(-S.Rational(21,2))*Bint)
assert val==S.Rational(238574617830087433,977738065920000000000000)*S.sqrt(3)
print('exact physical two-scale integral',val)

