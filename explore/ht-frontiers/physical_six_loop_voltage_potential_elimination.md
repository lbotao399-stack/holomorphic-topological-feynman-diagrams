# Exact elimination of all voltage potentials in the genuine strict six-loop graph

This applies the dimension-3w local hard-indicator transfer to the full strict nonbipartite six-loop graph at its fixed source, not just its cut fibre. It integrates all Schwinger times and all voltage coordinates explicitly as functions of the two remaining flow vectors. It does not solve the remaining twelve-dimensional signed integral or claim a numerical speedup.

Recall the graph edges (01,12,23,56,67,47,04,15,35,06,26,17,34). The old core is the four vertices {1,3,4,6}, with its single internal edge 34. Vertices 0 and 7 are twins on ports {1,4,6}, and 2 and 5 are twins on ports {1,3,6}. There are no edges joining the four leaf stars. Ground one core vertex. In every edge-max chart take the real physical current y with Bᵀy=λ and independent real top flow J with BᵀJ=0. These are each affine/cycle dimension six. Using the exact hard-indicator time transfer, all non-chart t are already removed; at e≠b the remaining factor is |y_e|^-1·1_(0<Δφ_e/y_e<1)·exp[−(J_e²/2)(Δφ_e/y_e)]. Chart b contributes δ(y_b−Δφ_b)e^(−J_b²/2). All odd factors and original current marks are independent of φ at fixed flows (the Grassmann generators still retain their local endpoint order). Zero-current lower-dimensional loci can be omitted for the present nonzero fixed source; the delta formula provides canonical limits if needed. Absolute convergence of the full signed graph permits the following conditional integrations.

**Explicit leaf elimination.** Orient each of the three edges outward from leaf v to core port i for this formula, flipping y_i,J_i consistently. Each indicator constrains φ_v to the open interval between φ_i and φ_i+y_i. Set
L_v=max_i(φ_i+min(0,y_i)), U_v=min_i(φ_i+max(0,y_i)),
β_v=(1/2)Σ_i J_i²/y_i, α_v=(1/2)Σ_i J_i² φ_i/y_i.
If no edge of this star is the chart edge, its entire potential integral is zero when L_v≥U_v, and otherwise
e^(α_v) [e^(−β_v L_v)−e^(−β_v U_v)]/β_v
times the product of |y_i|^-1 and its fixed odd/current insertion. At β_v=0 use e^(α_v)(U_v−L_v), a continuous divided-difference limit. This follows because the local Gaussian exponent is exactly α_v−β_v φ_v. If the chart edge lies on this leaf, its δ fixes φ_v=φ_i+y_i with unit Jacobian in the oriented formula; evaluate the other two indicators and exponent at that value instead.

**Final core potential elimination in each max chart.** If the chart edge is the core edge 34, integrate all four leaves by the displayed interval formula and use the chart relation in the core: two core φ coordinates remain. For each eliminated leaf select which port attains L_v and U_v, at most 9 choices. The corresponding feasibility and L_v<U_v conditions are linear in the core potentials. Thus ≤9^4 bounded polygon regions suffice (ties can be ignored or dealt with by a canonical partition). On each, expand the four leaf factors into at most 16 signed exponentials of affine forms, divided by the fixed β factors. If the chart lies on a star, one leaf is fixed by its δ and three are interval-integrated, with ≤9³ bounded core polyhedron regions in three variables and ≤8 exponentials. The fixed leaf's remaining indicators are linear constraints after substitution. These procedures cover every one of the 13 max charts, and all odd coefficients and finite current marks carry through unchanged. A bounded polygon/polyhedron may be triangulated exactly. For an n-simplex with vertices v_j, the integral of exp(−ℓ·φ) is n! Vol times the divided difference Σ_j exp(−ℓ·v_j)/∏_{i≠j}(ℓ·v_i−ℓ·v_j), with repeated values interpreted by continuity; this computes all remaining core volume factors. Potential denominators such as β=0 or colliding divided-difference nodes must be evaluated in their grouped limits, not termwise singularly.

More generally, before exploiting leaf stars the voltage domain at fixed y,J in any chart is a bounded polytope: each edge drop is between 0 and y_e up to orientation, and path bounds control every grounded voltage. The exponent is linear in φ. Active vertex constraints are edge differences and the chart constraint; any full-rank active set is a spanning-tree incidence minor with determinant ±1. Hence its candidate vertices are affine integer-linear functions of y, their feasibility is given by linear inequalities on each current sign chamber, and exponential-simplex integration always eliminates the n potential coordinates exactly. The graph-specific twin-star structure reduces this generic polytope step to two or three dimensions rather than six.

**Nontrivial exact interior leaf check.** Use chart b=34, t_e=1/2 for all other edges, and the previously fixed λ=(2,2,1,1001/1000,−1001/1000,−2,−2,−1). At leaf 0 oriented outward to ports (1,4,6), the port potentials are (6501/14000,499/7000,−499/14000), currents (499/7000,3001/3500,7499/7000) sum to λ_0=2, and chosen top cycle flow (16,−19,3) sums to zero. The hard interval is (6501/14000,7499/14000), actual φ_0=1/2, and β=22575211454250/11229745001, α=19060301268937/22459490002. This confirms a nondegenerate interior fixture and exact exponent line, not evaluation of even one flow region. The remaining complete integral is over the twelve-dimensional y,J flow product with all signed coefficients; no efficient deterministic cubature or full signed value has been inferred.

```python

from fractions import Fraction as F
from htk.graph import Graph
from htk.linalg import inverse,matmul,transpose
S=[(0,1),(1,2),(2,3),(5,6),(6,7),(4,7)]
T=[(0,4),(1,5),(3,5),(0,6),(2,6),(1,7),(3,4)]
E=S+T; G=Graph(8,E); B=G.incidence(); C=G.cycle_matrix()
t=[F(1,2)]*12+[F(1)]
W=[[F(x)/te for x in row] for row,te in zip(B,t)]
lam=[[F(v)] for v in (2,2,1,F(1001,1000),F(-1001,1000),-2,-2)]
phi=[p[0] for p in matmul(inverse(matmul(transpose(B),W)),lam)]+[F(0)]
Y=[(phi[i]-phi[j])/te for (i,j),te in zip(E,t)]
J=[sum((i+1)*a for i,a in enumerate(v)) for v in zip(*C)]
assert all(y!=0 for y in Y)
I=[i for i,e in enumerate(E) if 0 in e]
assert all(E[i][0]==0 for i in I)
f=[phi[E[i][1]] for i in I];y=[Y[i] for i in I];j=[J[i] for i in I]
assert sum(y)==2 and sum(j)==0
lo=max(min(fi,fi+yi) for fi,yi in zip(f,y))
hi=min(max(fi,fi+yi) for fi,yi in zip(f,y))
beta=sum(F(z*z)/(2*v) for z,v in zip(j,y))
alpha=sum(fi*F(z*z)/(2*v) for fi,z,v in zip(f,j,y))
assert lo<phi[0]<hi and beta!=0
for zz in (lo,phi[0],hi):
    assert sum((zz-fi)*F(z*z)/(2*v) for fi,z,v in zip(f,j,y))==beta*zz-alpha
print('port potentials',f)
print('leaf current',y,'top flow',j)
print('interval',(lo,hi),'actual phi0',phi[0],'beta',beta,'alpha',alpha)

```

The exact replay in this note was independently rerun. No new complete numerical or closed-form evaluation is inferred.
