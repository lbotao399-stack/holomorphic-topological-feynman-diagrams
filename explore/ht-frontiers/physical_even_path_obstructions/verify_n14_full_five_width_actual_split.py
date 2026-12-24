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
old=[Q(1,1000) if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]
marks=[E.index(a) for a in [(0,8),(1,2),(2,3),(5,6)]]
assert C[:,marks].rank()==4
assert C[:,[j for j in range(C.cols) if j not in marks]].rank()==C.rows
def data(aa):
 assert all(0<a<1 for a in aa)
 t=[1/a-1 for a in aa]
 values=old + [x for width in t for x in (1,width)]
 M=Cp*S.diag(*values)*Cp.T
 K=Cp[:,Anew].T*M.inv()*Cp[:,Anew]
 a=S.prod(aa)
 return M.det()*a,hf(K)/a
for sigma in (Q(2,3), Q(5,2), Q(9,2)):
 center=sigma/5
 e0=Q(1,36)
 group=[(center,)*5+(Q(1,2),),
        (center-e0,center+e0,center,center,center,Q(1,2)),
        (center-2*e0,center-e0,center,center+e0,center+2*e0,Q(1,2))]
 assert all(sum(aa[:5])==sigma and aa[5]==Q(1,2) for aa in group)
 actual=[data(aa) for aa in group]
 assert all(row==actual[0] for row in actual) and actual[0][0]>0 and actual[0][1]!=0
 print('physical n14, sixth width one; exact signed normalization at three splits, free sigma=',sigma)
