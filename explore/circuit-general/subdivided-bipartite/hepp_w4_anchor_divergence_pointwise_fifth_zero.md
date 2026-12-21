# Pointwise marked W4 quartic Wick identity

Work on the canonical W4 graph with edges in order
`(0,1),(0,2),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)`.
Use zero-based labels e0=(0,1), e1=(0,2), and the directed current mark e7=(3,5). Both edges incident to the base vertex 0 point outward. The argument works for any connected graph with this degree-two local structure and with the same complementary-minor Wick determinant form; it is independent of the source, Schwinger parameter values, and series/parallel evaluation. It is not a claim for arbitrary marked Wick observables or a vertex of higher degree.

## Grounded incidence and covariance

Give each edge a fixed positive Schwinger resistance r_e. Write T=diag(r_e), D=T^{-1}. Let B_full have +1 at the edge tail and -1 at its head, and let B be the matrix with vertex-0 row deleted. For this connected graph, the grounded Laplacian L=B D B^T is positive definite; never invert the floating full Laplacian. Let C be any full-row-rank matrix whose rows span ker(B), so C B^T=0. The identity B_full's row sum=0 implies C B_full^T=0 as well. Denote the e-th column of C by C_e, and let R be the ordered edge list excluding e0. Vertex 0 has only the two outward incidences, so C_1=-C_0.

For any total-zero source q, let q' omit vertex 0 and put j=D B^T L^{-1} q'. Then B_full j=q, and C T j=0. Take a centered real Gaussian current g with covariance G=(1/2) D B^T L^{-1} B D; equivalently g=D B^T L^{-1} theta with theta centered Gaussian of covariance L/2. Then C T g=0 almost surely. Direct multiplication gives Cov(g,B g)=(1/2)D B^T, and the row-sum identity extends this to Cov(g,B_full g)=(1/2) D B_full^T. In particular, g0+g1 has covariance zero with every g_e for e not incident to 0. This uses precisely the cut-current Gaussian covariance (not an unconstrained independent edge Gaussian).

## Signed determinant and vanishing

The marked Wick polynomial, up to factors independent of q, is the deterministic marked current j_7 times the Gaussian expectation of the determinant with stacked blocks
`[ C_R diag(g_R) ; C_R diag(j_R) ]`.
To check the signs directly, Laplace expand by the top four rows. Choosing sorted top edge set A and sorted complementary F gives det(C_A) det(C_F), permutation sign (-1) raised to the number of pairs i in A, j in F with i>j, the four-current Wick moment E[product_(e in A)g_e], and product_(e in F)j_e. This is the backend sign convention. Reversing a cycle-basis orientation multiplies both minors by the same determinant and does not change this sign. Edge e7 is kept in its original directed orientation throughout; the endpoint-vertex proof never reverses it.

In this 8-column determinant replace column e1 by the linear combination of columns with edge-index vector v=T_R+T0 e1, where T_R is the vector of resistances on R and e1 denotes its coordinate vector for edge e1. This multiplies the determinant by v_1=T1+T0>0, because the other seven columns are unchanged. The top of the new column is -T0 C_0(g0+g1): use C T g=0 and C_1=-C_0. The bottom is -T0 C_0(j0+j1)=-T0 C_0 q0 by the corresponding deterministic relation.

When q0=0, expand by the replaced column. All terms contain one factor g0+g1 and a product of three Gaussian edge currents drawn from R excluding e1. None of those edges is incident to 0 (e0 was already omitted), so every Wick pairing of g0+g1 is zero. Hence the Gaussian determinant and the marked Wick polynomial vanish pointwise. No floating anchor limit, boundary contribution, integration cancellation, or sampled Schwinger point is used. The nonzero +T1+T0 factor means no sign choice in this operation is ambiguous.

The Wick polynomial is homogeneous of degree five in q (four bottom currents and one marked current). Its exact vanishing on q0=0 implies divisibility by the linear form q0, in the polynomial ring of grounded sources. In the physical W4 canonical source q0=1 and only the other entries depend on t,p; its total degree in (t,p) is therefore at most four. The antisymmetric projection is exactly linear plus cubic, with no quintic. The linear t coefficient has p-degree <=3, so Simpson p integration and the four-node exact t stencil are sufficient. The six-node/Boole route remains an independent overqualified check. The W5 quintic cancels separately between two cores because they have the same slope. Together these are the degree boundary for the full two-source physical polynomial, under the established W4+W5 reduction.

A separate rational Laplace/Wick implementation confirmed six exact zero tests for two resistance vectors and nonzero controls for each. The determinant argument establishes the pointwise identity, not the finite tests.
