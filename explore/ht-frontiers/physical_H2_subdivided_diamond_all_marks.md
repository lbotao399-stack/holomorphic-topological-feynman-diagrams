# H=2 physical branching closure: subdivided diamond bank

A connected graph with edges b=(u,v) plus k branches s_i then (r_i parallel q_i) where s_i goes u to x_i and r_i,q_i go x_i to v, and each of s_i,r_i,q_i is a path of length two. All midpoint vertices distinct. Ground v; order each branch's edges as the s pair, r pair, q pair followed globally by b. Set H=2,T=1; n=2k, N=6k+1, V=4k+2. Pinned admissibility requires 3V_sub-2E_sub≥4 whenever E_sub nonzero and equality globally. For subsets with both endpoints, their initial direct edge gives margin 4; each branch with x absent contributes nonnegatively (any selected midpoint touches at most one endpoint), and with x present it contributes 3 for x minus at most three midpoint costs of one each. For one endpoint, initial margin 3; a branch with x present contributes at least 1 (at most two selected midpoint vertices touching both endpoint and x), while x absent contributes at least 1 if it supplies an edge. With neither endpoint the induced graph is a forest. Thus all inequalities hold. This is a more highly subdivided genuine branching family, not an assertion for general sources on all possible branching graphs.

Use the following fixed two-component midpoint source vectors on every branch: U=(1,0) on s, V=(0,1) on r, Q=(1,1) on q. Sources λ_x at the branch junctions and L at u may be arbitrary two-component vectors. Freeze t_b=1. Write s,r,q for path total resistances, a_s,a_r,a_q for their second-edge fractions, D=r+q, θ=r/D, R=s+rq/D, and z=Dθ(1−θ)/R. The cycle basis is (q−r,s+r−b) for each branch in order. The matrix M is diag(M_i)+vv^T, M_i=[[D,-r],[-r,s+r]], v selecting each outer slot, and U_K=prod(D_iR_i)(1+Σ R_i^-1). The same exact rank-one Gaussian construction as in the H=1 diamond-bank note gives independent local Gaussian blocks plus a common imaginary component i√x_b w_iη, where x_b=(1+ΣR_i^-1)^-1, w_i=M_i^-1(0,1), and η standard real normal.

## Local physical top coefficient and sign

Write χ=a_r V+a_q Q and χ^2 for its second component. With path-first currents y_s,y_r,y_q, the four holomorphic rows in the order (comp1 local,comp1 outer,comp2 local,comp2 outer) have coefficients
[0,-y_r^1,y_q^1,0,0,1];
[y_s^1,y_r^1,0,1,0,0];
[0,-y_r^2,y_q^2,0,-1,1];
[y_s^2,y_r^2,0,0,1,0]
in variables (ds,dr,dq,dt_s2,dt_r2,dt_q2). These rows follow from midpoint current jumps. Their 4-by-4 minors on columns (one total variable plus all three segment variables) are respectively (y_s^2, y_r^1, -y_q^1+y_q^2). Contracting the local top two-form matrices dM_i M_i^-1 dM_i and (dM_i w_i)(dM_i w_i)^T with those minors gives respectively
A=[r y_r^1+s y_s^2−q(y_q^1−y_q^2)]/(D R)=V_u^2/(D R),
B=[D(r y_r^1−q(y_q^1−y_q^2))−q r y_s^2]/(D R)^2
 =θ(1−θ)(λ_x^2+χ^2)/R²,
where V_u is the voltage vector u→v. The reductions use the midpoint values U,V,Q and the parallel junction voltage. The formal yielding polynomial is A−x_b η²B. In original edge order each macro/segment ordering contributes −1, canceling the (−1/2) sign for that branch. The projective volume sign is positive (b last, 6k even). The cycle basis orientation contributes +1. A spanning tree uses the direct edge and all branch edges except the second edge of r and the second edge of q, ; grounded determinant sign in this tree is +1 per branch (after moving b row first, each branch's four-by-four diagonal block has determinant +1), and tree/cotree permutation in each branch has one inversion (last r edge crosses first q edge) plus even interbranch crossings. Its fundamental cycles relative to the displayed (q−r,s+r−b) block have determinant −1 (they are outer, then local+outer), canceling the permutation sign per branch. Thus the displayed integral basis has positive stacked orientation. Reordering the global holomorphic rows to local four-row blocks is even, since two rows cross two at a time.

## Beta closure

Define Z_i=(1−z_i)a_{s_i}U+z_i(λ_{x_i}+U+χ_i), W_u=L+Σ_i Z_i and x_i=R_i^-1/(1+Σ R_i^-1). Kirchhoff gives V_u=x_b W_u, and Z_i^2=z_i(λ_{x_i}^2+χ_i^2). The segment Jacobians give s r q, and r,q→D,θ contributes D. With D=R z/[θ(1−θ)] and U_K^-5/2, both local coefficients then have the same positive scalar weight proportional to R^-2 z^-1/2(1−z) [θ(1−θ)]^1/2. The outer measure supplies x_b^(5/2), plus one x_b per branch, and R^-2 dR converts to d(R^-1). Thus the exact kernel for any original current word F is
K[F]=(π/12)^k Γ(5/2)/Γ(k+5/2) E[prod_i(W_u^2−η² Z_i^2) F(y)].
Independent laws: θ_i~Beta(3/2,3/2), z_i~Beta(1/2,2), all segment fractions independent uniform, x~Dirichlet(1,...,1,5/2) with last slot x_b, and η~N(0,1). The Beta normalizations are π/8,4/3 per block, times 1/2 from the Pfaffian.

To evaluate original marks, let J_i=x_i W_u−Z_i and C_i=J_i+λ_{x_i}+U+χ_i. The first currents of s,r,q are respectively J_i, (1−θ_i)C_i−a_{r_i} V, θ_i C_i−a_{q_i} Q; second currents add U,V,Q respectively. Also y_b=x_b W_u. Every word is a polynomial in the displayed variables, so finite Beta/Dirichlet/normal moments suffice. Compact-coordinate bounds and Gaussian moments prove absolute convergence.

## Exact fixture

At k=2, λ_x=L=0, E[Z_i^2]=1/5 (here superscript 2 means component, not square). Averaging η leaves 3 Z_1^2 Z_2^2 (component product), giving bare π²/10500. Canonical exact replay at unit resistances, edges (01,12,23,39,24,49,05,56,67,79,68,89,09), root 9, and the specified midpoint sources gave U_K=240, y_b=(1,2/5), and oriented physical Pf∧Ψ coefficient 1/4800 before U weight. Analytic block values A=1/30, B=1/36, x_b=3/5 give (1/4)E[(2−η²)^2]/60²=1/4800.
