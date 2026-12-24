# Whitney-twist covariance and the opposite-spoke four-loop tensor

## Exact graph identity for the exterior current

Suppose a connected graph is the union of edge-disjoint pieces G_A,G_B with the two common vertices u,v and no other shared vertices. Form its Whitney twist by reattaching G_B with u,v exchanged, leaving all its internal vertices labeled in place. Preserve the ordered edge indices and inherit directions in G_B by the same endpoint exchange. Fix the original graph's root in G_A (one may choose u). In the relative vertex positions keep G_A fixed and make the affine-linear change
     
    w_old = u_new + v_new − w_new
     
for every internal vertex w of G_B. The common vertices themselves stay fixed. Each oriented separation on G_A is unchanged; for **every** edge on G_B its old separation is minus the new separation, including edges incident to an exchanged hub and any direct u−v edge. For a radial primitive P_t=−Γ(d/2)R_t i_vω on mixed R^d, p→−p pulls P_t back with sign (−1)^(H+1), because the contracted vector is odd and the H surviving differentials change by (−1)^H. This sign holds before the width limit, with each width retained at its edge index; d' commutes with the linear substitution.

Let m be the number of internal vertices of G_B and E_B its edge count. The relative scalar-coordinate linear map has determinant (−1)^m. Thus comparing oriented integrated Ω∧d'B gives exactly the global sign (−1)^((H+1)(m+E_B)) with no extra signs when edge order and inherited directions are used: Ω contributes (−1)^(Hm), real orientation (−1)^m, and primitive inversion the factor just counted. Other chosen orders can be handled by their actual edge permutation and reversal signs. In H=T=1 this inherent symmetry sign is always +1. Since angular/origin cutoffs may be transported by this linear map and the established canonical exterior contact is independent of compact bump, the identity transports the entire holomorphic contact tensor on the associated test polynomial. This is a period identity before computing any integral, not an equality inferred from identical numerical graph values or automorphism counts. It is for the ordered radial exterior data and their already proved universal limiting extension; it does not identify different physical diagram weights.

## Application: doubled opposite spokes are fully solved

The previously undecided simple V6,E9 graph is 01 02 03 04 12 13 15 24 35. It consists of the diamond core (hubs 0,y, tips x,w) and two extra short paths, one doubling the spoke 0−x via a and the other doubling the opposite spoke y−w via b. Use block order (y,x,w,a,b), and order/orient edges
     
    [y,x,y−x,w,y−w,a,x−a,b−y,w−b].
     
Write centered A=z_a−z_x/2, B=z_b−(z_y+z_w)/2 and the reflected tip coordinate W=z_y−z_w. Twist the (w,b) piece across the hubs 0,y, i.e. put w'=y−w, b'=y−b. This gives the solved doubled-adjacent-spoke graph, with its coordinates (y,x,w',a,b'). The inherited two core edges of the twisted piece, when put in the adjacent convention, are in order [y−w',w'] rather than [w',y−w']; exchanging them costs a minus because both primitives have degree 1. Both b-arm edges are reversed relative to the adjacent convention, and reversals incur no sign at H=1. Holomorphic and real block determinants agree (two internal vertices reflected, determinant +1), as also predicted by the general twist construction. Finally the old centered factor B becomes minus the adjacent centered factor B'=z_(b')−z_(w')/2, canceling the one edge-order minus in every AB witness. Also W becomes z_(w'). Hence the full opposite graph has the following exact four-component tensor in its stated witness basis:
     
    Λ(AB z_y²)             = +4iπ^(19/2)/15,
    Λ(AB z_y(z_x+W))        = +4iπ^(19/2)/45,
    Λ(AB (z_x+W)²)          = +4iπ^(19/2)/45,
    Λ(AB (z_x−W)²)          = −4iπ^(19/2)/45.
     
The cubic sector Λ[AB(A²+B²)] is zero, transported from the adjacent graph (its even extra B powers do not change the sign comparison). All other tensor directions are zero or determined by these through the invertible linear substitution. In unreflected variables the scalar relation Λ[AB z_y(z_x+z_w)]=Λ(AB z_y²) is one immediate check: after twist the added difference term is odd under the adjacent graph's tip-exchange symmetry. This solves the remaining four-dimensional graph without a fresh Schwinger integral.

## Exhaustive check of what this graph identity does and does not settle

The exact enum four_loop_whitney_twist_exact_enumerator.py enumerates the same 20 simple six-vertex nine-edge classes, then enumerates each two-vertex edge separation and its twisted graph up to relabeling. It finds exactly four links between distinct simple isomorphism classes. Three links are among graph classes already proved zero by a proper Euler-zero set; the sole other link is precisely the adjacent/opposite spoke pair above. As the enumeration is on the complete finite set and computes every edge partition, composing further twists cannot connect any of the other five currently undecided classes to a distinct solved class by this operation. This is an explicit obstruction to trying to solve all remaining graphs by Whitney twists alone, not a proof that those other contacts are nonzero or zero. The current classification is nine graph-level zeros, six exact nonzero tensors, five undecided classes. No externally weighted diagram claim or entry-10 identification is implied.