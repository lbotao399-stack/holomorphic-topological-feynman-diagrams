# Full physical Pfaffian integration for parallel two-edge paths plus a direct edge

Consider the admissible H=T=1 family (m even two-edge paths P_i between u,v plus direct b, root v). Orient all edges from u to v along paths, grouped in path order, b last. Work on t_b=1. Midpoint source λ_i is arbitrary, source at u is L, root supplies balance. In the pinned normalized convention, the full unmarked kernel is
K[1]=(-1)^(m/2) π^(m/2)/(m+1) · prod_i λ_i.
Odd m gives zero by the odd-size physical Pfaffian. This result is for original oriented scalar sources, without a theory-specific raw heat normalization, Wick color factor or sum of graphs. No priority is claimed.

Use the integral basis P_i−b, distinct from the one-port local/crossing basis; det^(H+T)=1 protects total kernel orientation. Write T_i for the path resistance, g_i=1/T_i and G=Σ_i g_i. Then M=diag(T_i)+11^T and dM=diag(dT_i) on the chart. Sherman–Morrison gives (M^-1)_ij=−g_i g_j/(1+G) for i≠j. Thus the physical topological matrix has ij entry (g_i g_j/[2(1+G)])dT_i∧dT_j. Pfaffian pairing signs cancel the reordering signs of the differential wedges, so the coefficient of ordered dT_0∧...∧dT_(m−1) is exactly (m−1)!! [2(1+G)]^(−m/2) prod_i g_i. The holomorphic row ψ_i equals the within-path current form on the chart. Modulo dT_i that row is (y_(i,2)−y_(i,1))dt_(i,2)=λ_i dt_(i,2). Interlacing the dT block and second-edge block changes sign by (-1)^(m(m−1)/2)=(-1)^(m/2). The physical denominator is U^(3/2) with U=(prod T_i)(1+G).

Writing a_i=t_(i,2)/T_i gives path split Jacobian T_i, which cancels g_i from the Pfaffian. Then change T_i to g_i; the absolute scalar measure becomes prod g_i^(-1/2) (1+G)^(-(m+3)/2) dg da. Its integral is π^(m/2) Γ(3/2)/Γ((m+3)/2), and the Gaussian prefactor (m−1)!!/2^(m/2) gives net factor 1/(m+1). These integrals converge absolutely, including for every finite current word, because the currents below are bounded polynomials of compact simplex/cube variables.

## All original marked words

Normalize the positive scalar measure just calculated independently of the physical signed source factor. The a_i are independent uniforms on [0,1]. Independently set x_i=g_i/(1+G), x_b=1/(1+G); these have Dirichlet parameters (1/2,...,1/2,3/2). Let W=L+Σ_i a_i λ_i. Midpoint conservation and the voltage equation give
y_b=x_b W,    y_(i,1)=x_i W−a_i λ_i,    y_(i,2)=x_i W+(1−a_i)λ_i.
Therefore every marked kernel K[product of original edge currents] equals K[1] times the expectation of the displayed polynomials (also true when K[1]=0, because the density has the exact factor prod λ_i even then). Apply E[a^r]=1/(r+1) and the usual rising-factorial Dirichlet moments term by term. In particular, L=0, all λ_i=1 gives E[y_b]=3m/[2(m+3)]; for m=2 the bare and once-direct-marked values are −π/3 and −π/5.

An independent exact local replay for m=2, edges (01,13,02,23,03), t=(1,...,1), grounded vertex 3, and source (0,1,1), used the pinned cycle_matrix and exterior routines. It gave U=8, currents (−1/4,3/4,−1/4,3/4,1/2), and coefficient of dt_0dt_1dt_2dt_3 in Pf∧ψ_0∧ψ_1 equal to −1/16 before U weight, matching the factorized Pfaff formula. This exact resummation illustrates why unbounded one-port polynomial degree is not an algorithmic lower bound.

Independent exact checks also matched the determinant and original-edge currents at m=2,4,6,8 (two sets of rational inputs at each m), and matched the full exterior orientation at m=2,4 using the original cycle-matrix routines.
