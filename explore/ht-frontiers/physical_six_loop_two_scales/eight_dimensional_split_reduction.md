# Whole signed six-loop reduction in effective-triangle split coordinates

The actual strict primitive six-loop graph with b=34 admits four complete scalar integrations, from its 12-dimensional projective Schwinger period to 8 dimensions. The prior two complete scale integrations are followed here by one independent terminal-triangle split coordinate in each branch. The same determinant numerator and b insertion are retained. This is an exact representation, not a runtime or sign theorem for the remaining integral.

## Electrical and Jacobian identities

Use the three positive effective triangle edge conductances \(a=(a_{12},a_{13},a_{23})\) of one star, let \(\Delta(a)=a_{12}a_{13}+a_{12}a_{23}+a_{13}a_{23}\), and let \(a_{\bar i}\) be the conductance on the edge opposite port \(i\). Direct leaf elimination with physical conductances \(c_i=1/t_i\) gives \(a_{ij}=c_ic_j/\sum_k c_k\). Its positive inverse is \(t_i=a_{\bar i}/\Delta(a)\): indeed \(\Delta(a)=c_1c_2c_3/\sum_i c_i\). The inverse Jacobian is \(|\det dt/da|=\Delta(a)^{-3}\); write the derivative of \(a/\Delta(a)\) as an identity minus a rank-one update, and use \(\nabla\Delta\cdot a=2\Delta\) to get the extra determinant \(-1\). Permuting the three opposite coordinates does not change the absolute determinant. This is a genuine diffeomorphism of the positive star variables, not a transform of the signed numerator.

In one two-star branch let \(a'\), \(b'\) be its raw triangles. Set \(a'_e=\ell z_e \theta_e,\ b'_e=\ell z_e(1-\theta_e)\) with \(\ell>0\), \(\sum z_e=1\), all \(z_e>0\), and all \(\theta_e\in(0,1)\). Write \(a=z\theta,\ b=z(1-\theta)\), and \(r=\ell^{-1}\), so the six physical times are \(r\rho\) with \(\rho_{\ell i}=a_{\bar i}/\Delta(a)\) or \(b_{\bar i}/\Delta(b)\). The raw triangle change from \(a',b'\) to their coordinatewise sum and split gives Jacobian \(\prod_e (\ell z_e)\). The sum-to-\((\ell,z)\) Jacobian is \(\ell^2\), while the two star inverse Jacobians give \(\ell^{-12}\Delta(a)^{-3}\Delta(b)^{-3}\). Hence
\[
 d^6t=r^5 dr\,d^2z\,d^3\theta\;\frac{\prod_e z_e}{\Delta(a)^3\Delta(b)^3}.
\]
Both branches together, with \(r_A=rs,r_B=r\) and physical chart \(t_b=1\), give \(r^{11}s^5\) times the two shape weights above.

The branch three-port impedance depends only on \(z=a+b\): it is the inverse grounded Laplacian of the terminal triangle, denoted \(Z(z)\). Its cycle determinant is
\[
 U_{\rm branch}=\Delta(z)/[\Delta(a)\Delta(b)].
\]
Indeed the grounded Laplacian det is \(\gamma_0\gamma_1\Delta(z)\) after eliminating the leaves, and its product with \(\prod_i t_i\) is \(U_{\rm branch}\); per leaf \(\gamma\prod_i t_i=1/\Delta(a)\). For the coupled graph the normalizations remain those of the two-scale reduction:
\[
 U_0=s^2 U_AU_B Q(s),\quad K=s^2 U_AU_B L(s),\quad
 Q(s)=\det(sZ_A+Z_B),\quad L(s)=s(Z_A)_{11}+(Z_B)_{11}.
\]
In particular \(Q,L\) depend on the two outer triangle ratios per branch but on none of the six split coordinates.

## Exact simultaneous eliminated coordinates

After radial Beta summation and the s Jacobian, let \(P_0(s,\rho_A,\rho_B)=\sum_{k=31}^{55}s^k P_k(\rho_A,\rho_B)\) denote the full signed cleared polynomial numerator (no absolute replacement). The denominator of this expression is
\[
 s^{31}(U_A U_B)^{31/2}Q(s)^{21/2}L(s)^5.
\]
Support k=31,…,55 holds for the summed signed numerator by the existing exact radial integrability/degree argument. First collect in s, then expand each \(P_k\) in its finite time monomials; do not expand uncancelled radial terms in a way that loses the endpoint cancellations. Each s integral is one fixed conic integral depending only on \(z_A,z_B\), with absolute integrability for each allowed k since \(Q\) has degree 2, \(L\) degree 1 and all coefficients positive. With the branch shape weight inserted, the factor for a given monomial of times in one branch has, up to a \(z\)-only factor, precisely
\[
 \Big(\prod_i a_{\bar i}^{m_i}b_{\bar i}^{n_i}\Big)
 \Delta(a)^{25/2-\sum_i m_i}\,\Delta(b)^{25/2-\sum_i n_i}.
\]
Fix any two interior split fractions in each branch and vary its third split fraction \(u\) across \([0,1]\). Both \(\Delta(a)\) and \(\Delta(b)\) are affine in \(u\), and both remain strictly positive at the endpoints (they contain products of the other two strictly positive conductances). Hence each term is rational in \(u,\sqrt{\Delta(a)\Delta(b)}\) and has an elementary definite rational-conic primitive. All individual terms are finite for the fixed outside coordinates. The finite numerator expansion separates the two selected coordinates by branches; perform their two integrals as products of independent exact moments. This leaves \(2+2\) unintegrated split fractions and \(2+2\) normalized pure triangle ratios, hence dimension 8. For outer integration keep the indicated signed sum together: termwise absolute convergence at the joint outer boundary is not needed and is not asserted. Fubini is applied to the original absolutely integrable complete physical density and to the finite inner expansions on fixed interior outer fibres. This is not a quadrature approximation.

## Matched-impedance continuum and exact signed unequal fixture

On \(Z_B=\kappa Z_A\) (in any raw positive branch scale gauges), the scale quadratic is a multiple of \((s+\kappa)^2\) and the linear letter a multiple of \(s+\kappa\). For every k=31,…,55, its relative-scale monomial integral is elementary Beta:
\[
 \int_0^\infty s^{k-31}(s+\kappa)^{-26} ds
 = \kappa^{k-56} {\rm B}(k-30,56-k).
\]
At fixed A shapes, independently splitting the same three triangle conductances between its two stars gives a generally distinct B with the same effective impedance. With normalized \(z\) coordinates, this locus consists of common two triangle ratios and six independent split fractions; it is 8-dimensional in the 10-dimensional shape product, not merely identical branches.

For an actual B fixture take the physical B port order (1,6,3) and leaves (2,5), with first leaf times (18,12,6) and second leaf times (6,12,18), and take all A times 1. The two output B triangles have conductances equal to 1/11 times \((1/6,1/3,1/2)\) and \((1/2,1/3,1/6)\); A has total conductances \((2/3,2/3,2/3)\). Thus \(\kappa=11\). Direct large-graph radial coefficient evaluation gives \(U_0=15552 s^2(s+11)^2,\ K=20736 s^2(s+11)\) and, before \(U_0^{-21/2}\), \((-1/2)^3\), and \(10^{-18}\) source rescaling, the exact radial sum is
\[
 {25348730384770340158272182000025600\over77}s^{22}(s+11)^{12}
 [59486163895614061359 s^5-7838381999898843259241s^4-314490934655724353177994s^3-3190471247145239419476546s^2-22541129514957554148856869s-31557564787341891856197717].
\]
Hence the b-inclusive fibre changes sign in \(s\) but its integrated signed Beta sum is positive, exactly \(2589280182673937400791831\sqrt3/40406956614646096527360000000000000000\) in the scale measure \(r^{11}s^5 dr\,ds\). In affine branch shape coordinates fixing a B reference time to 18 and an A reference time to 1, the physical fibre density multiplies this result by 18 (the two coordinate-slice Jacobians), i.e. the denominator becomes \(2244830923035894251520000000000000000\). It does not establish sign on the full matched locus or full period.

## Six-component boundary evaluator with b insertion

Take physical port lists A=(1,6,4), B=(1,6,3), rather than source-reversed alignment here. Let the top flow total in A be \((j_1,j_6,-j_1-j_6)\), in B its negative, and on b it is \(-j_1-j_6\). Use the already verified six-coefficient branch formula with its two local independent Gaussians, then average the b-inclusive exterior product in the zero-mean outer two-dimensional Gaussian:
\[
 Z_{\rm outer}=Z_A+Z_B+t_b ee^T,\qquad e=(1,1)^T,\qquad
 \omega_b=-(\xi_3-\xi_4)(\eta_3-\eta_4).
\]
The Gaussian determinant product is \(\det Z_{\rm outer}\det L_A\det L_B=U(t)\) by the unimodular port and local current parametrization. Deterministic currents solve the grounded Kirchhoff equations, giving the other \(U^{-1}\); the universal \((-1/2)^3\) and exterior orientation remain as before. The polynomial coefficients are degree at most four in each branch's interface \(j\), degree at most eight before the outer Gaussian. The exact replay below matches an independent full cycle-minor sum at uniform times and a second strictly unequal rational fixture. This avoids assembling hundreds of partitions per shape when using the boundary evaluator; no new asymptotic timing claim.


Standalone [exact replay](eight_dimensional_split_reduction_1_replay.py).

Independent radial/Beta fixture replay:

Standalone [exact replay](eight_dimensional_split_reduction_2_replay.py).
