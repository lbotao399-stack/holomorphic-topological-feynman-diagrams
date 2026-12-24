

import sympy as S
from functools import lru_cache
from itertools import combinations
from htk.graph import Graph
x=S.symbols('s')
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
C=S.Matrix(Graph(8,E).cycle_matrix())
Btimes={(1,2):18,(2,6):12,(2,3):6,(1,5):6,(5,6):12,(3,5):18}
T=[Btimes.get(e,x) for e in E[:-1]]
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


# Full common numerator after multiplying K^5
N=S.cancel(D*K**5)
N=S.Poly(N,x)
assert set(k for (k,),v in N.terms())<=set(range(31,56))
assert S.factor(U/(x*x*(x+11)**2)).is_number and S.factor(K/(x*x*(x+11))).is_number
Uconst=S.cancel(U/(x*x*(x+11)**2));Kconst=S.cancel(K/(x*x*(x+11)))
val=-sum(co*S.Integer(11)**(k-56)*S.factorial(k-31)*S.factorial(55-k)/S.factorial(25) for (k,),co in N.terms())/(8*10**18*Uconst**S.Rational(21,2)*Kconst**5)
print('val', S.radsimp(val),float(val));assert val>0
