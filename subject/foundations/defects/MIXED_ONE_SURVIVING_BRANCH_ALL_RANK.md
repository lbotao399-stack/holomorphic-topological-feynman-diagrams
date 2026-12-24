# One surviving branch momentum in the all-rank mixed parallel-junction family

This note proves the k'=1 extension needed after zero-frequency branch reclassification, rather than inferring it from the transverse \(k'\ge2\) estimates. The graph is the m-loop parallel junction with \(m\ge2\), one interior x carrying projected momentum q and junction u carrying projected momentum p; all other long interiors have the compatible constant profiles. Real BCs can be mixed, including unlike signs on the sourced path. The two Schwinger cutoffs can be removed jointly for every nonzero pair \((p,q)\) in this reduced problem, with the same ordered Ward kernel, including \(p=\pm q\) and either axis. An odd projected p=0 or q=0 factor is identically zero. The result concerns fixed frequencies; no uniform estimate across all lost-anchor branch-zero hyperplanes of the larger multisite family follows from it.

## Physical orientation and projected source parity

Use orientation flags \(\epsilon_{a_i},\epsilon_{d_i}=+\) for edges directed along the long path root→interior→junction, and \(\epsilon_b=+\) for junction→root on the central edge. A minus flag reverses that edge from the canonical orientation. Define canonical BC signs \(a_i'=\epsilon_{a_i}\eta_{a_i},\ d_i'=\epsilon_{d_i}\eta_{d_i},\ b'=\epsilon_b\eta_b\). In one holomorphic and one real direction the two edge signs from this orientation reversal cancel when the real BC is flipped as in the repository convention. Independently, the literal outgoing count gives the same source parities:
\[
r_{x_i}=a_i' d_i',\qquad r_u=b'\prod_i d_i' .
\]
In detail, at x the four physical flag pairs \((+,+),(+,-),(-,+),(-,-)\) have outgoing counts \(1,0,2,1\), so multiply \(\eta_a\eta_d\) by \(+,-,-,+\) respectively. At the junction every reversed second edge flips \(r_u\), and reversal of the central edge flips it once more. A + parity uses cosine and a − parity uses \(i\sin\). In canonical signs the four possibilities \((a',d')=(+,+),(+,-),(-,+),(-,-)\) give x profiles cos, i sin, i sin, cos respectively; their junction parity is \(r_u=\rho,\ -\rho,\ \rho,\ -\rho\) respectively, with \(\rho=b'\prod_{i>1}d_i'\). The unsourced branches require \(a_i'=d_i'\). Thus all orientations are covered without imposing the wrong (same in all cases) cosine convention.

## Exact split reduction and its upper-face limitation

After convolving the unsourced interiors use base times \((b,a,d,Y_2,\ldots,Y_m)\), with residuals
\[
z_b=A-u,\quad z_a=A-x,\quad z_d=x-\sigma u,\quad z_{Y_i}=A-\sigma_i u .
\]
The holomorphic Gram matrix is \(M=\operatorname{diag}(a+d,Y_2,\ldots,Y_m)+b{\bf1}{\bf1}^T\) and its right-hand entries are \(\lambda_1 a-\lambda_0 b\), \(\lambda_iY_i s_i-\lambda_0 b\) for \(i>1\). In the Ward **bulk** the m−1 unsourced split slots must come from their own rows. The residual holomorphic base form is exactly
\[
h=h_bdb+h_ada+h_ddd,\quad
h_b=-\lambda_0-\sum_i\ell_i,\quad
h_a=\lambda_1-\ell_1,\quad h_d=-\ell_1,\quad
b h_b+a h_a+d h_d=0 .
\]
Both the real kernel and all other factors of this wedge are independent of the unsourced splits. Since h is affine in those splits, the exact average over their (cutoff-symmetric) intervals is their midpoint value; the Euler identity also holds at **every** split before averaging. In contrast, on an upper face of an unsourced branch a second holomorphic row supplies a base slot; its product can be quadratic in a different free split. No upper midpoint is used. The replay gives a nonzero rational upper-minor midpoint error.

There is one real spatial slot in each bulk Ward term, among b,a,d only. All \(Y_i\) slots are pure time slots. Indeed the Ward three-edge algebra in these first slots has the same relative sign as rank two: wedging h at the omitted slot cancels its index sign from the ordered real contraction. The remaining holomorphic prefactor satisfies \(\prod_{i>1}Y_i/\det M\le1/(a+b+d)\). Thus the grouped Laplace estimates give the time majorant \(C/(|z_a|+|z_b|+|z_d|)\), with every \(Y_i\) integral bounded by a constant. Any parity weights are constant across this computation.

## Every residual line, including exact phase resonances

Expand the projected waves into signed exponential components \(e^{i(pu+qx)}\); this notation in the next table uses their signed p,q. The Ward coefficients of the three possible omitted slots are proportional to \(iq\,\partial_u z_j-ip\,\partial_x z_j\), with the same common sign. Far from the origin the only potentially small residual lines are \(x\approx0\), \(u\approx0\) (all unsourced \(Y_i\) share that cone), and \(x\approx\sigma u\). On each cone the usual two tangent integrations by parts apply when its phase pairing is nonzero: the tangent respectively preserves the residuals \(z_a\), all \(z_b,z_{Y_i}\), or \(z_d\). Mixed BC weights do not alter the estimate.

When the tangent pairing vanishes, the spatial slot on that line has exactly zero Ward coefficient. The other two slots combine according to the following **exact** identities, with the common time and heat factors omitted:
\[
\begin{array}{c|c|l}
\text{small residual}&\text{resonance}&\text{bracket after combining slots}\\
z_a &p=0&
 h_b z_d/d+\sigma h_d z_b/b
 =-z_d a h_a/(bd)+h_d[(\sigma-1)A+z_a]/b\\
z_b\text{ and parallel }z_{Y_i}&q=0&
 h_a z_d/d-h_d z_a/a
 =z_a b h_b/(ad)+h_a[(1-\sigma)A+\sigma z_b]/d\\
z_d &p+\sigma q=0&
 h_a z_b/b+\sigma h_b z_a/a
 =-z_b d h_d/(ab)+h_b[(\sigma-1)A-\sigma z_d]/a .
\end{array}
\]
They use only the displayed Euler identity and \(z_a+z_d=\sigma z_b+(1-\sigma)A\), so stay exact after averaging and independently of the number and signs of unsourced paths. The first term in each row cancels the **small-slot time** against its time coefficient; trade the remaining large slot \(D_T/T\) for \(F_T/z\). The second term uses the same trade directly. On a cone of spatial radius r this improves the majorant to \(C(A+1+|z_{\rm small}|)/r^2\). On a fixed-width tube around the line it is absolutely integrable at infinity. Outside that tube differentiate twice transversely (nonzero phase); derivatives of order j cost \(|z_{\rm small}|^{-j}\), since the other residuals are large. In the \(u=0\) cone take a tube wide enough to contain every shifted parallel \(Y_i\) line. The tail then has uniformly bounded error \(C(1+\log M)/M\) beyond radius M, exactly as in rank two. These three cases include both signs of \(p=\pm q\) for each image and exponential mode and the nonzero one-frequency axes. No convergence claim is based on \(\chi=-1\) at a vertex where its proper projection is odd.

## Upper removal at arbitrary rank in this case

Use the closed surrogate and real fixed-degree normalization of MULTISITE_PARALLEL_JUNCTION_WARD.md. After rescaling an upper edge to one, keep the real profile as a plane wave in u,x with frequency \(\sqrt L(p,q)\), rather than bounding a growing shifted Gaussian source term. The upper holomorphic coefficients are controlled as follows, without averaging unsourced upper splits:

- If b,a, or d is upper, all unsourced splits are filled. The residual holomorphic base coefficient is bounded by \(C/(a+b+d)\le C\). The three active base edge slots contain the two spatial slots (one being the fixed upper edge) and the remaining real time slot; all \(Y_i\) are time slots.
- If path j among the unsourced branches is upper, \(1\le Y_j\le2\) in rescaled coordinates and the j-th split is prescribed by which edge is fixed. The unfilled unsourced row supplies one of \(dY_j,db\). If it supplies \(dY_j\), that is one real spatial slot and the remaining active group \(\{b,a,d\}\) has one spatial slot, with bound \(C/(a+b+d)\). If it supplies db, the first row must use a or d; b is then an independent spatial slot with integrable \(b^{-1/2}\), and the a,d pair carries one spatial slot with reciprocal \(1/(a+d)\). The j-th Y is a time slot in this alternative. Holomorphic derivatives and the prescribed split coefficients are bounded in either chart. The other unsourced split domains have lengths at most one.

Thus reserving portions of the positive spatial Gaussians gives a uniform upper scalar envelope
\[
C e^{-c[(x-A')^2+(u-A')^2]}
 \left(1+\frac1{|A'-x|+|A'-u|}\right),\qquad A'=A/\sqrt L .
\]
The translated near-coincidence ball has uniformly small integrated mass; away from it finite-time heat domination and Gaussian tails allow \(A',\varepsilon/L\to0\) in \(L^1(dx\,du)\) of the upper integrand before inserting its Fourier phases. Riemann–Lebesgue then removes the upper flux for every fixed nonzero (p,q), including resonances. Equivalently use the residual strip upper estimate of the two-site note. Together with the uniform lower bulk tails above and compact time convergence, this proves the simultaneous limit with the exact Ward signs. The m=2 result is a special case, not used as a premise for Gaussian rank or upper split simplification.

The checker independently verifies the physical parity formulas for 16,384 mixed orientation/sign assignments, the affine bulk average and an exact nonzero upper midpoint counterexample, and 80 dense complex Gaussian Ward components for a rank-three graph with one active branch and two unsourced ones. The reduction of a genuine zero branch momentum to an unsourced branch is a separate cutoff-level parity/convolution step. This does not prove continuity across a lost-anchor branch-zero hyperplane in a configuration with additional active momenta.
