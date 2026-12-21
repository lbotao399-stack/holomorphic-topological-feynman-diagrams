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
M0=C*S.diag(*[D if e in I or e==16 else 1 for e in range(17)])*C.T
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
e=E.index((8,9)); deltaM=D*C[:,e]*C[:,e].T
forms0,forms1=forms(M0),forms(M0+deltaM)

w,t=S.symbols('w t')
A,Z,W,ZW=[[x+(t-1)*(y-x) for x,y in zip(a,b)] for a,b in zip(forms0,forms1)]
u=[a+w*b for a,b in zip(A,W)];v=[a+w*b for a,b in zip(Z,ZW)]
L=S.factor(v[4]);g=S.factor(u[3]*L-v[3]*u[4]);
for k,F in [('L',L),('g',g),('lead',S.Poly(g*L,w).LC()),('gdisc',S.discriminant(g,w)),('res',S.resultant(g,L,w))]:print(k,S.factor(F))

f=[x for x,e in S.factor_list(g*L)[1]]
pairs=[S.factor(S.resultant(f[i],f[j],w)) for i,j in [(0,1),(0,2),(1,2)]]
print('pair',pairs);print('inf',[(S.Poly(x,w).LC().coeff(t),x.subs(w,0).coeff(t)) for x in f])
print('six',[(x,S.nroots(x)) for v in pairs for x,e in S.factor_list(v)[1]])

aa=[S.Poly(x,w).LC() for x in f]; bb=[x.subs(w,0) for x in f]
p12=aa[0]*bb[1]-aa[1]*bb[0]
p13=aa[0]*bb[2]-aa[2]*bb[0]
N=S.Poly(p13*aa[1],t); M=S.Poly(p12*aa[2],t); G=S.gcd(N,M); N=N.exquo(G);M=M.exquo(G)
crit=N.diff()*M-N*M.diff()
Q=S.Poly(S.prod(aa)*S.prod(pairs),t)
assert Q.degree()==9 and S.gcd(Q,Q.diff()).degree()==0
assert crit.degree()==4 and S.gcd(crit,crit.diff()).degree()==0 and S.gcd(crit,Q).degree()==0
print('lambda degree',N.degree(),M.degree(),'critical degree',crit.degree(),'gcds verified')
