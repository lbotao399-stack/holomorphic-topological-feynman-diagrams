# Full chart domain as bounded current polytopes and ordered voltage fibres

This is a real-variable decomposition of the complete normalized H=T=1 graph period, not a new exact integrated value and not a proof of elliptic growth at all even loops. It handles generic nonzero currents rather than restricting to the prior cut-aligned orthant.

Take V=n+2 and E=2n+1, a connected graph with oriented incidence B, an integral cycle basis C, fixed balanced source λ, and chart t_b=1. Select a spanning tree T containing b, R=T-b, and chords S=E\T; choose C_S=I and write x=y_S as affine coordinates for conserved currents. By construction Bᵀy=λ, C diag(t)y=0, M=C diag(t)Cᵀ and U=det M. Assume the full physical signed density is absolutely integrable (for strict graphs this follows from the proper-edge slack |P|<2 rank(P) proof). Assume nonzero fixed λ and no identical zero-edge current, so the analytic zero loci y_e=0 can be omitted as null sets. The latter condition holds for strictly primitive tight graphs here: a tight simple strictly primitive graph cannot have an articulation point since the two connected sides with the cut vertex counted in both have summed maximum E≤2(V+1)−6=2V−4<2V−3; then connected-prefix/suffix orderings with prescribed adjacent endpoints give the vanishing obstruction via tree limits. Alternatively the exact ordering table verifies it directly in the six-loop example.

**Complete current image.** Orient each actual y_e along its positive flow sign. The sign graph must be acyclic because t_e>0 implies a strict potential drop along each such edge. Conversely any conserved current vector with all y_e≠0 and acyclic sign orientation is realized: choose a strictly monotone potential along a topological ordering, define t_e=(B φ)_e/y_e>0, and scale all potentials so t_b=1. Thus the generic current image is the disjoint union of relatively open polytopes given by conservation and each acyclic sign pattern. They are bounded: an acyclic nonnegative flow decomposes into source/sink paths, each edge magnitude bounded by the total positive source. Their finitely many boundaries correspond to some zero currents.

**Complete fibre at fixed current.** For a total vertex ordering compatible with the orientation, use consecutive positive potential gaps g_1,...,g_(n+1). Equal potential values at vertices not connected by an edge are harmless fibre-null boundaries, so subdivide into strict orderings. Edge times are explicitly the sum of gaps between their endpoint positions divided by |y_e|. If the chart edge endpoints span k consecutive gaps, its condition gives Σ_{those gaps} g_i=|y_b|. Consequently the fibre domain for that order is exactly a positive (k−1)-simplex of this total times an independent (n+1−k)-dimensional positive orthant. The precision is linear in the gaps; no hidden inequalities remain. A coordinate convention is to eliminate any one of the k gaps through the affine sum, with the other n gaps as coordinates.

**Volume and signs.** Along arbitrary chart variations, differentiation of stationarity gives M dx=−C diag(y)dt. Holding t_R fixed gives ∂x/∂t_S=−M⁻¹ diag(y_S), hence the positive inverse Jacobian from t to (x,t_R) is U/∏_{S}|y_e|. At fixed x, the transformation from grounded vertex potentials to tree edge drops has determinant ±1. Choose one chart endpoint as ground and fix the other using t_b=1; deleting its row/column gives the same determinant magnitude for the remaining n tree drops. Dividing each by signed y_e gives t_R, so magnitude ∏_{R}|y_e|⁻¹. Passing between vertex potentials and consecutive gaps with one chart gap eliminated also has absolute determinant one: every difference map on a spanning path tree is unimodular and the chart equation has coefficient ±1 on its chosen gap. Thus the positive coarea Jacobian from (x,g_free) to all chart times is
U/∏_{e≠b}|y_e|.
Keep the original signed exterior scalar coefficient evaluated at these times, multiplied by this positive Jacobian; it requires no additional sign if written against positive coordinate volumes. Equivalently one can restrict the Gaussian top rows to the gap directions and use the holomorphic stationarity map −M dx to recover the corresponding signed determinant formula. This transfers the full absolutely integrable signed period to finitely many bounded current polytopes with explicit simplex/orthant voltage fibres, not yet a finite closed moment evaluation. Boundary orientation cells and their approaching denominators cannot be discarded in a rigorous crossing-limit computation.

**Portable two-loop scalar check.** K4−e oriented (01,02,12,13,23), b=23, grounded λ=(1,2,3), times (2,3,5,7,1). The solved current in that order is (−11/105,116/105,74/105,25/21,101/21); the unique compatible descending vertex order is 1,0,2,3. Its potential gaps are (22/105,116/35,101/21), so both unbounded fibre coordinates are preceding gaps and the chart fixes the last. At this point U=105 and positive coarea Jacobian 102102525/94424.

```python

from fractions import Fraction as F
from math import prod
y=(F(-11,105),F(116,105),F(74,105),F(25,21),F(101,21))
g=(F(22,105),F(348,105),F(101,21))
times=(g[0]/abs(y[0]),g[1]/abs(y[1]),sum(g[:2])/abs(y[2]),sum(g)/abs(y[3]),g[2]/abs(y[4]))
assert times==tuple(map(F,[2,3,5,7,1]))
p,q,c=times[0]+times[1],times[3]+1,times[2]
U=p*q+c*(p+q)
assert U==105
print('gaps',g,'times',times,'positive coarea Jacobian',U/prod(map(abs,y[:-1])))

```

The exact portable control independently reproduced the three potential gaps, all five original times, and the positive coarea Jacobian.
