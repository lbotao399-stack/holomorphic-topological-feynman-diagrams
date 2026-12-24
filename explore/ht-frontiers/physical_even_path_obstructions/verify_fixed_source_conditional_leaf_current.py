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


from itertools import product
u,v=(0,4)
e=E.index((u,v));assert e in J
Ep=E+[(u,10),(v,10),(u,11),(v,11)]
Aold=I; Anew=I+[18,20]
Bbig=S.Matrix(Graph(12,Ep).incidence()).T
Xbig=Bbig[:,[j for j in range(len(Ep)) if j not in Anew]]
assert Xbig.cols==11 and Xbig.rank()==11
Cp=S.zeros(10,len(Ep));Cp[:8,:len(E)]=C
for k in range(2):
 Cp[8+k,e]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
assert Bbig*Cp.T==S.zeros(Bbig.rows,Cp.rows)
g=S.Integer(1)
r1,r2=S.Rational(3,4),S.Integer(2)
assert r1<g<r2
rvec=[r1,r2]
s=sum(1/v for v in rvec)
c=S.Rational(1,1000)
old=[c if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]
j0=S.Matrix([
 (S.Integer(1) if a in A else S.Integer(-1))/old[e0] if e0 in J else S.Integer(0)
 for e0,(a,b) in enumerate(E)
]+[1/g,0,1/g,0])
source=Bbig*j0
out=[]
for dq in [-S.Rational(1,24),0,S.Rational(1,24)]:
 qvec=[g*s/2+dq,g*s/2-dq]
 assert sum(qvec)==g*s and all(0<q<1 for q in qvec)
 gav=[r*q for r,q in zip(rvec,qvec)]
 W=old+[x for r,g_i in zip(rvec,gav) for x in (g_i,r-g_i)]
 D=S.diag(*W)
 M=Cp*D*Cp.T
 delta=[q-g/r for q,r in zip(qvec,rvec)]
 v0=S.Matrix([0]*8+[d/g for d in delta])
 rhs=Cp*D*j0
 assert rhs==S.Matrix([0]*8+[(g_i-g)/g for g_i in gav])
 assert M*v0==rhs
 y=j0-Cp.T*v0
 assert Bbig*y==source and Cp*D*y==S.zeros(10,1)
 assert y[:17]==j0[:17]
 assert [y[17+2*i]+y[18+2*i] for i in range(2)]==[1/g]*2
 out.append(M)
 print('actual unequal positive totals, one below g; exact fixed-source current and exterior differential factors at split',qvec)
assert out[0]==out[1]==out[2]
jac=S.Matrix([[0,r1],[r2*s,-r2]])
assert abs(jac.det())==s*r1*r2
print('conditional Schwinger Jacobian and split-independent precision verified')
