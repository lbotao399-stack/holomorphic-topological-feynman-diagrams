from htk.graph import Graph
from htk.linalg import *
g=Graph(3,[(0,1),(1,2),(2,0)])
B=g.incidence(); C=g.cycle_matrix(); L=matmul(transpose(B),B)
Y=matmul(B,solve(L,transpose(B[:2])))
U=det(matmul(C,transpose(C)))
J=det([[1]*3]+[[C[0][e]*Y[e][i] for e in range(3)] for i in range(2)])
D=J/(3*U**2)
assert (D,D*Y[1][0],D*Y[1][0]**2/2)==(Fr(1,27),Fr(-1,81),Fr(1,486))
g=Graph(4,[(0,1),(0,2),(0,3),(1,2),(1,3)])
B=g.incidence(); C=g.cycle_matrix()
L=matmul(transpose(B),B); M=matmul(C,transpose(C)); Mi=inverse(M)
Dms=[[[C[i][e]*C[j][e] for j in range(2)] for i in range(2)] for e in range(5)]
Pf={}
for i in range(5):
 for j in range(i+1,5):
  p=matmul(matmul(Dms[i],Mi),Dms[j])[0][1]
  q=matmul(matmul(Dms[j],Mi),Dms[i])[0][1]
  Pf[(1<<i)|(1<<j)]=-(p-q)/2
Y=matmul(B,solve(L,[[1],[2],[3]]))
psi=[one_form([C[i][e]*Y[e][0] for e in range(5)]) for i in range(2)]
assert det(M)==8 and Y[0][0]==Fr(-1,4)
assert matmul(B,solve(L,transpose(B)))[0][1]==Fr(1,4)
assert Pf[3]==Fr(1,8) and wedge_all([Pf]+psi)[15]==Fr(-9,8)

print('pinned triangle and odd K4-e exact orientation replay passed')
