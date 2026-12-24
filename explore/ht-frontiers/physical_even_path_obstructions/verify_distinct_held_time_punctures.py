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


returnPairs=[(0,4),(0,4),(1,7),(1,7)]
returnEdges=[E.index(pair) for pair in returnPairs]
assert all(q in J for q in returnEdges)
E=E+[(u,k+10) for k,pair in enumerate(returnPairs) for u in pair]
Cp=S.zeros(12,len(E));Cp[:8,:17]=C
for k in range(4):
 Cp[8+k,returnEdges[k]]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
C=Cp
newI=tuple(18+2*k for k in range(4));I=I+list(newI)
B=S.Matrix(Graph(14,E).incidence())
assert B.T*C.T==S.zeros(13,12)
assert B[[j for j in range(len(E)) if j not in I],:].rank()==13
for mask in range(1,1<<14):
 nv=mask.bit_count()
 if nv<2: continue
 ec=sum(1 for u,v in E if (mask>>u)&(mask>>v)&1)
 assert ec<=2*nv-3
D=1000000

from sys import argv
WIDTH=1000000001
CROSS=1
M0=C*S.diag(*[WIDTH if j in newI else (CROSS if j in returnEdges else (D if j in I or j==16 else 1000)) for j in range(len(E))])*C.T
Ci=C[:,I]
A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
def forms(M0):
 def calc(z,w):
  M=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(z-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(w-1)*D*C[:,A3[3]]*C[:,A3[3]].T
  Q=D*C[:,A3[0]]*C[:,A3[0]].T;R=D*C[:,A3[1]]*C[:,A3[1]].T
  a=M.det(); b=(M+Q).det()-a; c=(M+R).det()-a
  d=(M+Q+R).det()-a-b-c
  L=D*a*(C[:,A3[0]].T*M.inv()*C[:,A3[1]])[0]
  assert b*c-a*d==L**2
  return (a,b,c,d,L)
 A=calc(0,0); Z=tuple(b-a for a,b in zip(A,calc(1,0))); W=tuple(b-a for a,b in zip(A,calc(0,1)))
 ZW=tuple(d-a-b-c for a,b,c,d in zip(A,Z,W,calc(1,1)))
 return A,Z,W,ZW
he=E.index((8,9)); deltaM=D*C[:,he]*C[:,he].T
forms0,forms1=forms(M0),forms(M0+deltaM)

w,t=S.symbols('w t')
A,Z,W,ZW=[[x+(t-1)*(y-x) for x,y in zip(a,b)] for a,b in zip(forms0,forms1)]
u=[a+w*b for a,b in zip(A,W)];v=[a+w*b for a,b in zip(Z,ZW)]
L=S.factor(v[4]);g=S.factor(u[3]*L-v[3]*u[4]);
print('L',L);print('g',g)
f=[x for x,e in S.factor_list(g*L)[1]]
aa=[S.Poly(x,w).LC() for x in f]; bb=[x.subs(w,0) for x in f]
for z,a,b in zip(f,aa,bb):print('factor coefficients',a.coeff(t),a.subs(t,0),b.coeff(t),b.subs(t,0))
ri=[S.factor(S.resultant(f[i],f[j],w)) for i,j in [(0,1),(0,2),(1,2)]]
print('pair',ri)
N=S.Poly((aa[0]*bb[2]-aa[2]*bb[0])*aa[1],t); M=S.Poly((aa[0]*bb[1]-aa[1]*bb[0])*aa[2],t); G=S.gcd(N,M);N=N.exquo(G);M=M.exquo(G)
crit=N.diff()*M-N*M.diff()
F=S.Poly(S.prod(aa)*S.prod(ri),t)
assert F.degree()==9 and S.gcd(F,F.diff()).degree()==0
assert crit.degree()==4 and S.gcd(crit,crit.diff()).degree()==0 and S.gcd(crit,F).degree()==0
assert N.degree()==M.degree()==3

ff10=[
(1006012025041043032012000000,1007017037050053040015000,-1006007009024018000000,-1005001005017006997),
(28056473724559336584361250000,111974475672452728251778000,28056445918948058584166750,84029613921284393473389),
(1004010022032037034014001000000,1006021041055075069028003000,-2005005011018009000000000,5011012023028010001)]
A10=[a*t+b for a,b,c,d in ff10];B10=[c*t+d for a,b,c,d in ff10]
D10=[A10[i]*B10[j]-A10[j]*B10[i] for i,j in [(0,1),(0,2),(1,2)]]
F10=S.Poly(S.prod(A10)*S.prod(D10),t)
assert F10.degree()==9 and S.gcd(F10,F10.diff()).degree()==0
assert S.gcd(F,F10).degree()==0
print("all nine n12 genuine finite points distinct from n10")
