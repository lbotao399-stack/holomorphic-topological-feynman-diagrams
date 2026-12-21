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


from itertools import combinations
from functools import lru_cache
from sys import argv
P=int(argv[1]) if len(argv)>1 else 1000003

m=2;r=1;h=5;Max=8
from math import comb
xi0=1000
base=[S.Rational(1,xi0) if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]+[1]*4
phi=S.Matrix([int(j in A) for j in range(11)])
j0=S.diag(*[1/S.Rational(x) for x in base])*B*phi
Co=C[:8,:17]
old=[j for j in range(17) if j!=16]
new=[18,20]
Ce=Co[:,e]
A0=Co*S.diag(*[base[j] if j!=e else 0 for j in range(17)])*Co.T

from itertools import product
E0=[E.index(q) for q in [(0,8),(1,2),(2,3),(0,4)]]
W=[1000*Co[:,j]*Co[:,j].T if i<3 else Co[:,j]*Co[:,j].T for i,j in enumerate(E0)]
M0=A0-sum(W[:3],S.zeros(8))
dct={}
for bit in product((0,1), repeat=4):
 dct[bit]=(M0+sum((v*X for v,X in zip(bit,W)),S.zeros(8))).det()
def coeff(indices,z):
 j=2
 poss=list(product((0,1),repeat=len(indices)))
 r=0
 for t in poss:
  B=[0,0,z,0]
  for k,l in zip(indices,t):B[k]=l
  r+=(-1)**(len(indices)-sum(t))*dct[tuple(B)]
 return r
z=S.symbols('z')
inds=[[],[0,3],[1],[0,1,3]]
F=[S.Poly(coeff(q,0)+z*(coeff(q,1)-coeff(q,0)),z) for q in inds]
assert all(Fi.degree()==1 and Fi.nth(1)>0 for Fi in F)
roots=[-p.nth(0)/p.nth(1) for p in F]
assert len(set(roots))==4
print("a00,d1_0,a0_y,d1_y exact affine roots")
for x in roots:print(x,float(x))
R=S.cancel(F[0].as_expr()*F[3].as_expr()/(F[1].as_expr()*F[2].as_expr()))
assert S.degree(S.numer(R),z)==S.degree(S.denom(R),z)==2
print("a00*d1_y/(d1_0*a0_y)",R)
