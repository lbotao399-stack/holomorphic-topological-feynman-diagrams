
from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000

e=E.index((0,4));assert e in J
E=E+[(0,10),(4,10),(0,11),(4,11)]
Cp=S.zeros(10,len(E));Cp[:8,:17]=C
for k in range(2):
 Cp[8+k,e]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
C=Cp
I=I+[18,20]
B=S.Matrix(Graph(12,E).incidence())
assert B.T*C.T==S.zeros(11,10)
assert B[[j for j in range(len(E)) if j not in I],:].rank()==11

for mask in range(1,1<<12):
 nv=mask.bit_count()
 if nv<2: continue
 ec=sum(1 for u,v in E if (mask>>u)&(mask>>v)&1)
 assert ec<=2*nv-3
D=1000000

from sys import argv
WIDTH=int(argv[2]) if len(argv)>2 else 1000000001
CROSS=int(argv[3]) if len(argv)>3 else 1
M0=C*S.diag(*[WIDTH if j in (18,20) else (CROSS if j==e else (D if j in I or j==16 else 1000)) for j in range(len(E))])*C.T
Ci=C[:,I]

# Use normalized old held widths and fixed source tree flow lambda= B^T j0.
g0=S.Integer(1);xi=S.Integer(1000)
base=[1/xi if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]+[1,1,1,1]
phi=S.Matrix([int(j in A) for j in range(11)])
j0=S.diag(*[1/S.Rational(x) for x in base])*B*phi
v=S.Rational(3,2);q0=S.Rational(3,4);u=S.Rational(1,4)
b=1/(xi+v/g0)
def trial(gm):
 s=v/gm; r1=1/(s*u);r2=1/(s*(1-u))
 c=1/(xi+s*(gm/g0-1))
 g1=q0*r1;g2=(v-q0)*r2
 T=base[:];T[e]=c;T[17:]=[g1,r1-g1,g2,r2-g2]
 assert all(x>0 for x in T)
 M=C*S.diag(*T)*C.T
 y=j0-C.T*M.inv()*C*S.diag(*T)*j0
 assert B.T*y==B.T*j0 and C*S.diag(*T)*y==S.zeros(10,1)
 assert y[e]==1/c and all(y[j]==j0[j] for j in range(17) if j!=e)
 assert y[17]+y[18]==1/g0 and y[19]+y[20]==1/g0
 assert c/(1+c*s)==b
 K=Ci.T*M.inv()*Ci
 @lru_cache(None)
 def haf(I):
  if not I:return S.Integer(1)
  i,*L=I
  return sum(K[i,j]*haf(tuple(L[:k]+L[k+1:])) for k,j in enumerate(L))
 return M.det()/(r1*r2*(1+c*s)), r1*r2*haf(tuple(range(10)))
anchor=trial(S.Integer(2))
assert anchor[1]!=0
assert anchor==trial(S.Integer(3))==trial(S.Integer(4))
XX,G,V,U,Q=S.symbols("xi g v u q",positive=True)
ss=V/G; r1=1/(ss*U);r2=1/(ss*(1-U));cc=1/(XX+ss*(G/g0-1))
E=[cc,r1,r2,Q*r1,(V-Q)*r2]
det=S.simplify(S.Matrix(E).jacobian([XX,G,V,U,Q]).det())
target=cc**2*ss**2*r1**3*r2**3/G
assert S.simplify(det-target)==0 or S.simplify(det+target)==0
print("exact jointly conditioned current, determinant, full marked Wick and Jacobian verified")
