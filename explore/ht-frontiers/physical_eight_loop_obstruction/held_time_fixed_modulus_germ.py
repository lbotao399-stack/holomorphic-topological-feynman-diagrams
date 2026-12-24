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

a,b,z,w=S.symbols("a b z w")
es=[E.index((8,9)),E.index((1,9))]
assert all(e in I and e not in A3 for e in es)
def interpolation(bits,vals):
 return tuple(sum(vals[i][k]*S.prod(x if i[j] else 1-x for j,x in enumerate(bits)) for i in vals) for k in range(len(next(iter(vals.values())))))
from itertools import product
ff={}
for i in product(range(2),repeat=2):
 MM=M0+sum(((i[j]-1)*D*C[:,e]*C[:,e].T for j,e in enumerate(es)),S.zeros(8))
 ff[i]=forms(MM)
G=[interpolation((a,b),{i:ff[i][j] for i in ff}) for j in range(4)]
A,Z,W,ZW=G
U=[S.expand(x+w*y) for x,y in zip(A,W)]
V=[S.expand(x+w*y) for x,y in zip(Z,ZW)]
L=V[4];g=S.factor(U[3]*L-V[3]*U[4]);print('g factors',g)
q=S.Poly(g*L,w)
Q3,Q2,Q1,Q0=[S.expand(q.nth(i)) for i in (3,2,1,0)]
num=256*(Q2**2-3*Q3*Q1)**3
den=Q3**2*(Q2**2*Q1**2-4*Q3*Q1**3-4*Q2**3*Q0-27*Q3**2*Q0**2+18*Q3*Q2*Q1*Q0)
at={a:1,b:1}
# Compute derivatives by substituting truncated coefficients, exact over Z.
def jets(p):
 p=[S.Poly(x,a,b) for x in (Q3,Q2,Q1,Q0)]
 vals={k:[int(t.diff((a,k[0]),(b,k[1])).eval({a:1,b:1})) for t in p] for k in [(0,0),(0,1),(1,0),(0,2),(2,0),(1,1)]}
 return vals
jQ=jets(q)
print('branch q leading and constant anchor',jQ[(0,0)][0],jQ[(0,0)][-1])
aa,bb,cc,dd=S.symbols("aa bb cc dd")
coef=(aa,bb,cc,dd)
nn=256*(bb**2-3*aa*cc)**3
dden=aa**2*(bb**2*cc**2-4*aa*cc**3-4*bb**3*dd-27*aa**2*dd**2+18*aa*bb*cc*dd)
X=dict(zip(coef,jQ[(0,0)]))
J0=S.cancel(nn.subs(X)/dden.subs(X))
f=nn-J0*dden
F={k:sum(S.diff(f,x).subs(X)*y for x,y in zip(coef,jQ[k])) for k in [(0,1),(1,0),(0,2),(2,0),(1,1)]}
for k,d1,d2 in [((0,2),(0,1),(0,1)),((2,0),(1,0),(1,0)),((1,1),(1,0),(0,1))]:
 F[k]+=sum(S.diff(f,x,y).subs(X)*u*v for x,u in zip(coef,jQ[d1]) for y,v in zip(coef,jQ[d2]))
s=-F[1,0]/F[0,1]
s2=-(F[2,0]+2*s*F[1,1]+s*s*F[0,2])/F[0,1]
assert s and s2
for p in [1000003,1000033]:
 def mod(x):x=S.Rational(x); return int(x.p)*pow(int(x.q),-1,p)%p
 print(p,'slope curvature',mod(s),mod(s2))

fs=[x for x,e in S.factor_list(g*L)[1] if x.has(w)]
for f in fs: print('f=',f)
sl=[S.Poly(f,w).nth(1) for f in fs];ic=[S.Poly(f,w).nth(0) for f in fs]
d12=sl[0]*ic[1]-sl[1]*ic[0];d13=sl[0]*ic[2]-sl[2]*ic[0]
N=d13*sl[1];M=d12*sl[2]
l0=S.cancel(N.subs(at)/M.subs(at))
br=S.factor(N-l0*M)
print('lambda0=',l0)
print('fixed lambda local factors degrees',[(S.degree(f,a),S.degree(f,b),int(f.subs(at)==0)) for f,e in S.factor_list(br)[1]])
Jbr=[S.diff(br,u).subs(at) for u in (a,b)]
assert S.cancel(s+Jbr[0]/Jbr[1])==0
