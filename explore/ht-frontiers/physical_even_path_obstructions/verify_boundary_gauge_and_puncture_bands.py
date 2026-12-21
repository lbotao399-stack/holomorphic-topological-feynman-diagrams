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
es=[E.index((8,9)),E.index((0,4))]
assert es[0] in I and es[1] not in I and all(e not in A3 for e in es)
def interpolation(bits,vals):
 return tuple(sum(vals[i][k]*S.prod(x if i[j] else 1-x for j,x in enumerate(bits)) for i in vals) for k in range(len(next(iter(vals.values())))))
from itertools import product
ff={}
for i in product(range(2),repeat=2):
 MM=M0+sum(((i[j]-1)*(D if j==0 else 1)*C[:,e]*C[:,e].T for j,e in enumerate(es)),S.zeros(8))
 ff[i]=forms(MM)
G=[interpolation((a,b),{i:ff[i][j] for i in ff}) for j in range(4)]
A,Z,W,ZW=G
U=[S.expand(x+w*y) for x,y in zip(A,W)]
V=[S.expand(x+w*y) for x,y in zip(Z,ZW)]
L=V[4];g=S.factor(U[3]*L-V[3]*U[4]);print('g factors',g)

fs=[x for x,e in S.factor_list(g*L)[1] if x.has(w)]
assert len(fs)==3 and all(S.degree(f,w)==1 for f in fs)
As=[S.Poly(f,w).nth(1) for f in fs]; Bs=[S.Poly(f,w).nth(0) for f in fs]
ds=[S.expand(As[i]*Bs[j]-As[j]*Bs[i]) for i,j in [(0,1),(0,2),(1,2)]]
F=S.Poly(S.prod(As)*S.prod(ds),a,b)
F0=S.Poly(F.eval(b,0),a);F1=S.Poly(F.eval(b,1),a)
print('shape bidegrees',F.degree(a),F.degree(b))
for t in [F0,F1]:print('boundary/fixture',t.degree(),S.gcd(t,t.diff()).degree())
print('gcd distinct widths',S.factor(S.gcd(F0,F1).as_expr()))
for i,f in enumerate(fs):print('factor',i,f)
for i,d in enumerate(ds):print('pair determinant',i,S.factor(d))

fac=S.factor_list(F.as_expr(),a,b)[1]
assert len(fac)==9 and all(e==1 and S.degree(f,a)==1 and S.degree(f,b)<=1 for f,e in fac)
assert F0.degree()==F1.degree()==9 and S.gcd(F0,F0.diff()).degree()==S.gcd(F1,F1.diff()).degree()==0
assert S.gcd(F0,F1).degree()==0
wid=S.Rational(1,10000000000)
bands=[]
for f,e in fac:
 p=S.Poly(f,a)
 u,v=p.nth(1),p.nth(0)
 assert u.subs(b,0)*u.subs(b,wid)>0
 assert S.expand(S.diff(u,b)*v-u*S.diff(v,b))!=0
 q0,q1=[S.cancel(-v.subs(b,x)/u.subs(b,x)) for x in [0,wid]]
 bands.append((min(q0,q1),max(q0,q1),q0,q1))
bands.sort()
gaps=[bands[i+1][0]-bands[i][1] for i in range(8)]
assert min(gaps)>0
print('sorted bands',[(float(x),float(y)) for x,y,_,_ in bands])
print('certified minimum separation exact',S.factor(min(gaps)),float(min(gaps)))

a0=[S.Poly(x.subs(b,0),a) for x in As];b0=[S.Poly(x.subs(b,0),a) for x in Bs]
for a1,b1,z in zip(a0,b0,As):
 assert a1.degree()==1 and a1.nth(1)*b1.nth(0)-a1.nth(0)*b1.nth(1)!=0
d12,d13,d23=[a0[i]*b0[j]-a0[j]*b0[i] for i,j in [(0,1),(0,2),(1,2)]]
N=d13*a0[1];M=d12*a0[2];gcd=S.gcd(N,M);N=N.exquo(gcd);M=M.exquo(gcd)
C=N.diff()*M-N*M.diff()
assert N.degree()==M.degree()==3 and C.degree()==4 and S.gcd(C,C.diff()).degree()==0 and S.gcd(F0,C).degree()==0
assert F0.degree()==9 and S.gcd(F0,F0.diff()).degree()==0
print('boundary cyclic gauge regular at infinity, exact nine plus four')
