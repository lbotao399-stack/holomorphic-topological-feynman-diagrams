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
def hf(M):
 @lru_cache(None)
 def f(I):
  if not I:return 1
  i,*L=I
  return sum(M[i,j]*f(tuple(L[:k]+L[k+1:])) for k,j in enumerate(L))
 return f(tuple(range(M.rows)))

RT=S.Integer(1000001001)
old=[1 if j==e else (10**6 if j in I or j==16 else 1000) for j in range(17)]
def data(u):
 s=2/RT; a1,a2=s*u,s*(1-u);r1,r2=1/a1,1/a2
 assert min(r1,r2)>1000
 values=old+[1000,r1-1000,1000,r2-1000]
 M=Cp*S.diag(*values)*Cp.T
 K=Cp[:,Anew].T*M.inv()*Cp[:,Anew]
 return M.det()*a1*a2, hf(K)/(a1*a2), (a1,a2)
g=data(S.Rational(1,2))
for u in [S.Rational(3,4),S.Rational(4,7)]:
 z=data(u)
 assert z[:2]==g[:2] and z[2]!=g[2]
assert g[0]>0 and g[1]!=0
print("actual finite n10 signed Hafnian normalized and determinant verified invariant at three distinct splits")
