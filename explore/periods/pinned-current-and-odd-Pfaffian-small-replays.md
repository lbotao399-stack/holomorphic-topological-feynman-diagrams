# Pinned physical current and odd Pfaffian: two exact checks

Repository: lbotao399-stack/holomorphic-topological-feynman-diagrams, pin a2a2f09724735498075b8050a9ec0b02d33f87c7. Read code/htk/CONVENTIONS.md §§1–2, papers/unified/sections/s02_kernel.tex and explore/circuit-general/six-loop-source-polynomials/dipole.md. In its oriented incidence, b_e has +1 at the tail, −1 at the head, and Λ=B^T t^-1 B. The mark −∂/∂z_f^i inserts y_f^i=(t_f^-1)b_f^TΛ^-1 λ^i into the oriented physical kernel. Thus for the named dipole λ^i=b_e, the auxiliary real-current covariance equals t_e^-1 y_f^i. It is first source response, not identification of all Gaussian Wick moments with the physical source word. The topological physical covariance is the differential two-form −(1/2)dM M^-1 dM in canonical cycles and enters the Pfaffian. Signs additionally use projective edge order and graph cycle orientation; the physical ordered BV operation has its own parity and color contractions. Auxiliary scalar Grassmann pairing does not replace these.

Triangle: ordered edges (01,12,20), root 2, H=2,T=0, unit resistance, source columns λ^1=b_0, λ^2=b_1. Canonical C=(1,1,1), U=3, currents rows (2,-1), (-1,2), (-1,-1), all divided by 3. With a=(1,1,1), det[a;Ψ]=1 and a·t=3. The physical oriented density is 1/27. Mark −∂_(z_1^1) gives −1/81; raw coefficient (z_1^1)^2 is 1/486 (includes Taylor 1/2).

Odd K4−e: ordered edges (01,02,03,12,13), root 3, H=T=1, unit resistance, λ=(1,2,3), κ=0. Canonical C rows (1,-1,0,1,0), (1,0,-1,0,1); M=((3,1),(1,3)), U=8. The dt_0∧dt_1 coefficient of the physical Pfaffian is +1/8, whereas the scalar auxiliary current covariance for these edge labels is +1/4. The dt_0∧dt_1∧dt_2∧dt_3 coefficient of Pf∧ψ_0∧ψ_1 is −9/8. Use projective density sign (-1)^4 and t_4=1; including U^-3/2 gives −9/(128√2). The y_0 mark gives +9/(512√2) since y_0=−1/4.

Replay using the pinned graph/linear algebra modules (do not modify the checkout):
```python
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
```