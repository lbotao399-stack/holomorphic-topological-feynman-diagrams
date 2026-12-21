# Primitive physical K3,3: bare vanishes despite nonzero density

Use pinned original H=T=1 kernel with n=4, lexicographic oriented edges from L={0,1,2} to R={3,4,5}, root 5. This is a genuinely non-series-parallel simple graph; for example the four disjoint connected branch sets {0,3},{1,4},{2},{5} form a K4 minor. It is 3-vertex-connected. Pinned admissibility at D=2 holds since 9=2·6−3, and any proper induced subgraph with at least three vertices has ≤2V_sub−4 edges (directly, if it has a left and b right vertices then E=ab and a,b≤3, with (3,3) excluded); the two-vertex edge is the trivial tight case. Thus it has no proper loop-bearing admissibility-tight induced subgraph. The pinned kernel states absolute convergence for admissible graphs, allowing the oriented variable changes below. Any finite current word is bounded at fixed sources by the spanning-tree current representation.

The bare oriented integral is a homogeneous degree-four polynomial in the balanced vertex source (one factor per holomorphic cycle, Pfaffian source-independent at κ=0). A transposition within either bipartition induces three transpositions of edge indices, sign −1. Vertex relabeling and root transport have sign power D=2, and no oriented edges reverse, so pinned reordering gives sign −1 (edge order sign raised to D+1). Thus the source polynomial is alternating separately in the three sources per part. On the balanced source hyperplane the two Vandermondes still divide it: individual factors follow by setting the corresponding pair equal, and all six linear differences are pairwise nonassociate in that polynomial ring. Their product has degree six. Bare therefore vanishes identically.

This does not follow from pointwise vanishing: at t=(2,1,...,1) (last gauge edge fixed one), source (1,2,3,4,5,-15), exact canonical exterior replay yields U=117 and coefficient −5/117 of dt_0∧...∧dt_7 before U^-3/2. The selected e_0 current is −15/13. The physical integrand therefore has a genuine sign-changing contribution at this fixed source as its absolutely convergent integral is zero.

More generally let P_m(y) be any homogeneous current polynomial of degree m invariant under permutations within each part and under transposing the 3-by-3 edge matrix (at the purely polynomial level). Examples include sum_e y_e^m. The integrated coefficient has degree m+4 and must still be divisible by the two Vandermondes. Swapping the parts transposes the array of edges, an odd permutation, and reverses all edges. The edge orientation kernel factor from reversals is (-1)^(9D)=+1, whereas the homogeneous polynomial receives (-1)^m from the currents. Hence the quotient by the Vandermondes has parity (-1)^(m+1) under swapping the parts. For m=0,1 it is zero by degree. At m=2 its degree-zero constant must be anti-invariant, hence zero. At m=3 its degree-one symmetric invariant must be a multiple of the total sum of sources, which is zero. At m=4 the only allowed degree-two separately symmetric anti-swap polynomial on the balanced space is a multiple of the difference of centered quadratic norms of the two parts. This is an allowed channel, not evidence of actual nonvanishing; the result does not say any given individual edge mark vanishes.

Exact no-write pointwise checker with the pinned Graph and exterior algebra modules:
```python
from htk.graph import Graph
from htk.linalg import *
g=Graph(6,[(i,j) for i in range(3) for j in range(3,6)])
B=g.incidence();C=g.cycle_matrix();n=4;N=9
def check(ts,lam):
 ts=list(map(Fr,ts))
 W=[[B[e][j]/ts[e] for j in range(5)] for e in range(9)]
 Y=matmul(W,solve(matmul(transpose(B),W),[[x] for x in lam]))
 M=matmul([[C[i][e]*ts[e] for e in range(9)] for i in range(4)],transpose(C));Mi=inverse(M)
 dM=[[[C[i][e]*C[j][e] for j in range(n)] for i in range(n)] for e in range(8)]
 Pf=[[{} for j in range(n)] for i in range(n)]
 for a in range(8):
  for b in range(a+1,8):
   p=matmul(matmul(dM[a],Mi),dM[b]);q=matmul(matmul(dM[b],Mi),dM[a])
   for i in range(n):
    for j in range(i+1,n):
     c=-(p[i][j]-q[i][j])/2
     if c:Pf[i][j][(1<<a)|(1<<b)]=c
 P=[one_form([C[r][e]*Y[e][0] for e in range(8)]) for r in range(4)]
 return det(M),wedge_all([pfaffian_forms(Pf)]+P).get(255,0),Y
assert g.tight(2)
U,W,Y=check([2]+[1]*8,[1,2,3,4,5])
assert (U,W)==(Fr(117),Fr(-5,117))
assert Y[0][0]==Fr(-15,13)
print(U,W,Y[0][0])
```
