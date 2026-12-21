# Complete physical periods as a fixed-width local delta/flow transfer

This is an exact whole-graph Schwinger-integrated transfer, stronger in interface dimension than the tree-replica construction in [the earlier real-replica transfer](physical_full_tree_replica_max_chart_transfer.md). Its state dimension depends only on vertex frontier width, not on loop number or mark degree for a single original-current monomial. The states are continuous kernels/distributions; this is not a polynomial-time or fixed-parameter quantitative integration theorem, and no new closed six-loop period is claimed.

**Domain and conventions.** Use H=T=1, even n, V=n+2, E=2n+1, oriented grounded incidence B, integral cycle rows C, t>0, M=C diag(t)Cᵀ and U=det M. The fixed balanced source is λ and deterministic oriented current y(t) satisfies Bᵀy=λ and C diag(t)y=0. Take the physical exterior sum with complementary top/hol chart minors and the factor U^(-3/2). The universal Pf factor (-1/2)^(n/2) and one overall exterior orientation are restored at the end. Partition the summed basic projective form into max-edge charts b; each has t_b=1 and all other times in (0,1). Assume proper edge slack |P|<2 rank_graph(P) on every nonempty proper edge set, as holds in the strict primitive family. This yields absolute convergence, also with finite current marks.

**Exact deterministic current delta.** For every positive t and any polynomial test F(y),
∫ dy dφ δ(Bᵀ y−λ) ∏_e δ(t_e y_e−(Bφ)_e) F(y)= U(t)^(-1)F(y(t)).
Indeed δ on each edge first sets y=diag(1/t)Bφ and gives ∏ t_e^(-1). The remaining grounded Laplacian delta evaluates the unique potential and gives det(Bᵀ diag(1/t)B)^(-1); their product is U^(-1) by the spanning-tree determinant identity. Both determinants are positive. Ground only one vertex and omit its redundant source delta. No random approximation to the physical currents and no tree expansion are involved.

To supply the remaining U^(-1/2) and top Wick factors, use a single real edge flow J with δ(BᵀJ), weight exp(−Σ_e t_e J_e²/2), and global Gaussian factor (2π)^(-n/2). Choosing tree pivots for the divergence constraints gives J=CᵀX with unit absolute Jacobian, then the integral yields U^(-1/2) times the required covariance moments. The full fixed-t expression is now local in y, J, and grounded vertex potential φ. Encode the signed top/hol exterior partition using two Grassmann vertex divergences. In an edge Berezin convention, put P_e=(Bξ)_e and Q_e=(Bη)_e for the two odd vertex multipliers. For e≠b use the odd linear tensor J_e Q_e−y_e P_e and for b the bilinear −P_b Q_b. This follows by integrating two edge odd variables against their vertex-multiplier Gaussian, with the fixed global edge order. Expansion gives exactly the two complementary cycle minors and their wedge shuffle; current mark monomials multiply the local y_e factors at their edges. Thus no global determinant is needed for the transfer apart from the fixed orientation and Gaussian constant.

**All local Schwinger times can be removed safely.** For any fixed exterior partition, integrating absolute J factors first yields at most const ∏_{e in top I} t_e^(-1/2) times the exact U^(-3/2) and bounded deterministic current powers (acyclic flow decomposition bounds y by Σ λ_+). Since I is a forest and the time chart is maximal, the usual ordered ratio sector estimate has slack |P|−3h(P)/2−|I∩P|/2 ≥ rank(P)−|P|/2>0. Thus absolute Fubini is valid in each max chart for its signed terms. Its local positive time integral for e≠b is
K_e(y_e,J_e,φ)=∫₀¹ δ(t y_e−(Bφ)_e) e^(−t J_e²/2)dt
= |y_e|⁻¹ 1_{0<(Bφ)_e/y_e<1} exp[−((Bφ)_e/y_e) J_e²/2]  (y_e≠0).
For b retain δ(y_b−(Bφ)_b) e^(−J_b²/2). At y_e=0 use the first formula as a positive pushforward kernel. For a fixed nonzero source on the strict graph, no edge current is identically zero and each zero locus is real analytic null, so the displayed ordinary kernel suffices almost everywhere. The null-locus claim follows from connected prefix/suffix endpoint orderings and tree limits (an explicit standard-library check is available for the six-loop graph). The derivation with Schwinger/delta kernels remains exact even at such exceptional currents, without assuming a pointwise density there. Choosing an unrestricted rather than maximal chart would invalidate the termwise absolute bound; no such step is used.

**Fixed vertex-frontier interface.** Sweep a path decomposition, process each edge once with its endpoint potentials present, and at each active vertex retain φ_v, accumulated y divergence, accumulated J divergence, and two odd vertex generators ξ_v,η_v. An edge adds signed y_e,J_e to the endpoint accumulators and contributes its local K_e and original marked/odd factor. When forgetting a vertex, impose its two divergence constraints (λ_v,0), integrate its potential and extract its two Grassmann coefficients according to the fixed orientation; the grounded vertex constraints are omitted as usual. Continuous dimension is at most 3w on a frontier of size w, and the odd coefficient space has size at most 2^(2w). This is independent of n and per-edge mark powers for a single mark monomial (finite sums use linearity). The chart edge delta is a positive local equality kernel; it can also be represented by a linear elimination while its endpoints are active. No spanning tree partitions, replica counts, long path lookup, or linked hidden current inverses remain. For the canonical infinite strict family, process the eight-vertex old core, retain its four terminals and sweep the alternating chain with a single moving frontier; a frontier size ≤8 is sufficient independent of the number of growth steps.

Treat intermediate objects as pushforward kernels, not necessarily pointwise smooth functions. One may first restrict t≥ε, impose bounded real variables and |y_e|≥η where appropriate, and carry chart and divergence constraints as linear equality kernels. The finite truncated operations are then local pushforward/integration and odd coefficient extraction; no product of undefined distributions is needed. Recover the full chart by removing the cutoffs at the level of the final absolutely integrable coefficients, using the positive absolute bound established above. In particular this result does not claim uniform boundedness of intermediate kernels or an efficient rational cubature for the continuous variables. It proves a fixed-width exact transfer representation of complete signed periods.

## Strict six-loop normalization snapshot

At all t_e=1 (the edge of each max-chart cube), with the previously fixed physical source, grounded Laplacian determinant and cycle determinant are both U=720. Thus the deterministic delta integral supplies 1/720 and the remaining one real flow supplies 1/√720, as required. The exact actual signed exterior numerator after omitting the common Pf factor is −12376688227987973/1800000000000000000, nonzero; restoring (-1/2)^3 makes it +12376688227987973/14400000000000000000, before the common U^(-3/2). This validates normalization against the conventional cycle-matrix expression on the strict graph; it does not integrate its times.

```python

from htk.graph import Graph
from itertools import combinations
from functools import lru_cache
from math import prod
p=1000003
def inv(M):
 n=len(M);A=[[x%p for x in row]+[int(i==j) for j in range(n)] for i,row in enumerate(M)]
 D=1
 for j in range(n):
  k=next(i for i in range(j,n) if A[i][j])
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;A[j]=[x*pow(v,-1,p)%p for x in A[j]]
  for i in range(n):
   if i!=j and A[i][j]:
    w=A[i][j];A[i]=[(x-w*y)%p for x,y in zip(A[i],A[j])]
 return [r[n:] for r in A],D%p
def determinant(M):
 A=[[x%p for x in row] for row in M];n=len(A);D=1
 for j in range(n):
  k=next((i for i in range(j,n) if A[i][j]),None)
  if k is None:return 0
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;w=pow(v,-1,p)
  for i in range(j+1,n):
   if A[i][j]:
    m=A[i][j]*w%p
    for l in range(j+1,n):A[i][l]=(A[i][l]-m*A[j][l])%p
 return D%p
def tr(A):return list(zip(*A))
def mul(A,B):return [[sum(x*y for x,y in zip(r,c))%p for c in tr(B)] for r in A]

from fractions import Fraction as F
from htk.linalg import inverse,matmul,transpose
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
g=Graph(8,E);B=g.incidence();C=g.cycle_matrix();n=len(C);N=len(E)
M0=matmul(C,transpose(C)); L0=matmul(transpose(B),B)

Mi=inverse(M0);K=matmul(matmul(transpose(C),Mi),C)
lam=[F(2),F(2),F(1),F(1001,1000),F(-1001,1000),F(-2),F(-2)]
Y=[a[0] for a in matmul(matmul(B,inverse(L0)),[[x] for x in lam])]
@lru_cache(None)
def haf(I):
 if not I:return F(1)
 a,*J=I
 return sum(K[a][b]*haf(tuple(J[:j]+J[j+1:])) for j,b in enumerate(J))
def realdet(A):
 A=[[F(x) for x in r] for r in A]; D=F(1)
 for j in range(len(A)):
  k=next((i for i in range(j,len(A)) if A[i][j]),None)
  if k is None:return F(0)
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  x=A[j][j];D*=x
  for i in range(j+1,len(A)):
   if A[i][j]:
    v=A[i][j]/x;A[i]=[a-v*b for a,b in zip(A[i],A[j])]
 return D
U=realdet(M0);Ldet=realdet(L0);assert U==Ldet
Z=F(0)
for I in combinations(range(N-1),n):
 J=tuple(i for i in range(N-1) if i not in I)
 a=realdet([[r[i] for i in I] for r in C])
 b=realdet([[r[i] for i in J] for r in C])
 if a*b: Z+=(-1)**sum(i>j for i in I for j in J)*a*b*haf(I)*prod(Y[i] for i in J)
print('U',U,'Ldet',Ldet,'physical divided numerator',Z,'full normalization Pf factor',Z*F(-1,2)**3)
assert Z

```

Independent six-loop replay reproduced U=720 and both normalized exterior numerators exactly. A [complete two-loop hard-kernel check](physical_k4e_full_hard_indicator_benchmark.md) verifies the normalization after integration.
