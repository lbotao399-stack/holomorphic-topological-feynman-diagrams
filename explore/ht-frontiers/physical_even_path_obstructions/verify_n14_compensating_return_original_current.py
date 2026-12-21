from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8 and len(E)+12==29
D=1000
M0=C*S.diag(*[D if e in I or e==16 else 1 for e in range(17)])*C.T
Ci=C[:,I]


from itertools import product
u,v=(0,4)
e=E.index((u,v));assert e in J
Ep=E+[(j,k) for k in range(10,16) for j in (u,v)]
Aold=I; Anew=I+[18,20,22,24,26,28]
Bbig=S.Matrix(Graph(16,Ep).incidence()).T
Xbig=Bbig[:,[j for j in range(len(Ep)) if j not in Anew]]
assert Xbig.cols==15 and Xbig.rank()==15
Cp=S.zeros(14,len(Ep));Cp[:8,:len(E)]=C
for k in range(6):
 Cp[8+k,e]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
assert Bbig*Cp.T==S.zeros(Bbig.rows,Cp.rows)
def hf(M):
 @lru_cache(None)
 def f(I):
  if not I:return 1
  i,*L=I
  return sum(M[i,j]*f(tuple(L[:k]+L[k+1:])) for k,j in enumerate(L))
 return f(tuple(range(M.rows)))


Q=S.Rational
xi=S.Integer(1000);g0=S.Integer(1)
old=[1/xi if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]
j0=S.Matrix([
 (S.Integer(1) if a in A else S.Integer(-1))/old[e0] if e0 in J else S.Integer(0)
 for e0,(a,b) in enumerate(E)
]+[1/g0,0]*6)
source=Bbig*j0
v=Q(3,2)
a_weights=[Q(k,21) for k in range(1,7)]
assert sum(a_weights)==1
beff=1/(xi+v/g0)
def case(g,shift):
 s=v/g
 rr=[1/(s*u) for u in a_weights]
 c=1/(xi+s*(g/g0-1))
 q=[v/6+shift,v/6-shift]+[v/6]*4
 assert all(0<x<1 for x in q) and sum(q)==v and g>beff*v
 leaves=[qi*ri for qi,ri in zip(q,rr)]
 T=old[:];T[e]=c
 T += [x for leaf,r_i in zip(leaves,rr) for x in (leaf,r_i-leaf)]
 assert all(t>0 for t in T)
 D=S.diag(*T)
 M=Cp*D*Cp.T
 z=S.Matrix([0]*8+[(g_i/g0-1)/r_i for g_i,r_i in zip(leaves,rr)])
 assert M*z==Cp*D*j0
 y=j0-Cp.T*z
 assert Bbig*y==source and Cp*D*y==S.zeros(14,1)
 assert y[e]==1/c and all(y[j]==j0[j] for j in range(17) if j!=e)
 assert [y[17+2*k]+y[18+2*k] for k in range(6)]==[1/g0]*6
 assert c/(1+c*s)==beff
 K=Cp[:,Anew].T*M.inv()*Cp[:,Anew]
 print('exact original n14 physical current at mean',g,'and compensated return',c)
 return M.det()/(S.prod(rr)*(1+c*s)),S.prod(rr)*hf(K)
anchor=case(Q(1,500),Q(1,16))
assert anchor[1]!=0
assert anchor==case(S.Integer(2),Q(-1,16))==case(S.Integer(4),0)
print('same effective-width determinant and full signed fourteen-mark Hafnian')
