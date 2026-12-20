# General pure-holomorphic fixed-vertex cutoff limits in UV-face degree

Let \(\Gamma\) be a finite connected ordered directed graph with \(N\) edges, without self-loops. In each of \(H\) complex directions choose a nonempty fixed vertex set \(F_c\), with prescribed complex positions paired with their actual conjugates; integrate the vertices \(I_c=V\setminus F_c\). Set all fixed endpoint differentials to zero, use arbitrary holomorphic sources on \(I_c\), and allow any finite word of original holomorphic edge currents. Use the normalized fixed-vertex heat form of [DEFECT.md](DEFECT.md). Suppose
\[
m=\sum_{c=1}^H(N-|I_c|)=N-1 .
\]
Then all of the following hold:

* Each upper face \(t_e=L\) is absolutely integrable down to \(t_f=0\) for the other times.
* Each individual lower face of \([\varepsilon,L]^N\) has a finite limit as \(\varepsilon\downarrow0\) at fixed \(L\). Its signed compactified current-image representation is described below. In general this need not be an ordinary restriction of the time-space form to \(t_e=0\), because other times can collapse on surviving current branches.
* The sum of the limiting inward lower integrals equals the sum over the absolutely integrable upper faces. That sum also has a finite limit as \(L\to\infty\), in this order of limits.

No additional bulk admissibility condition is imposed. The sources here have no antiholomorphic component. There is no assertion about forms of another degree, real or image directions, integrated endpoint positions, or a renormalized/contact distribution. The result establishes existence and a controlled integral representation, not general elementary values or an efficient evaluator. This theorem does not require a novelty claim about other regularization frameworks.

## 1. Exact rational coordinate map and closedness

For each complex direction independently, use the incidence \(B=(B_b,B_f)\) ordered by integrated and fixed vertices. Put \(t=\operatorname{diag}(t_e)\) and \(A=B_b^Tt^{-1}B_b\), which is positive definite on the integrated variables because the graph is connected and grounded; the empty matrix case is allowed. The Gaussian mean current \(J\) is
\[
J=t^{-1}\left[
 B_b A^{-1}(\lambda-B_b^Tt^{-1}B_f\bar z_f)+B_f\bar z_f
 \right],\qquad B_b^T J=\lambda.
\]
Choose a constant particular current \(J^0\) with \(B_b^TJ^0=\lambda\) and an ordered real rational row basis \(C\) for \(\ker B_b^T\). Thus \(J=J^0+C^T\ell\) with the exact coordinate map
\[
\ell=(CC^T)^{-1}C(J-J^0).
\]
If there are no relative rows, this direction contributes a scalar only. Differentiating \(CtJ=CB_f\bar z_f\), with fixed data held constant, gives
\[
 -C\operatorname{diag}(J)\,dt=CtC^T\,d\ell .
\]
The right determinant cancels the directional heat factor in the Gaussian wedge formula. Choose the fundamental relative cycle basis from a rooted spanning forest in DEFECT.md; then the determinants are exactly equal. Changing to any other fixed real rational basis only rescales the displayed top form by a constant, with the reciprocal change in the prefactor. The scalar Gaussian exponent in this direction equals \(-z_f^T B_f^T J\): writing the grounded Schur complement as \(S\) and the harmonic extension as \(E=-A^{-1}B_b^Tt^{-1}B_f\), both expressions are \(\lambda^T E z_f-z_f^T S\bar z_f\). There are no barred-barred Wick contractions, so current words simply evaluate at \(J\).

Concatenate the ordered \(\ell\)'s over the directions into \(m\) complex coordinates. Up to the repository's fixed incidence and edge-order sign, the pushed-forward form is precisely the pullback of the entire holomorphic top form
\[
W(J(\ell))\,\exp\!\left(-\sum_c z_{f,c}^T B_{f,c}^T J_c(\ell_c)\right)
           d\ell_1\wedge\cdots\wedge d\ell_m .
\]
Here \(W\) is the given current word and all \(J(\ell)\) are affine functions. That form is closed, even with the word. Stokes therefore identifies the sums over the lower and upper faces at positive finite cutoffs. With increasing surviving edge indices and one-based index \(e\), the inward lower orientation and the outward upper orientation both have the coefficient \((-1)^{e-1}\). This identification is independent of the following convergence argument.

## 2. Uniform decay in current space

Decompose \(J=J_\lambda+J_x\), the rooted current driven by the integrated source and the homogeneous Kirchhoff current driven by the fixed conjugate values, respectively. For any unit source-to-ground or unit dipole in a real positive conductance graph, each edge current has modulus at most one. Indeed, orient its nonzero currents from higher to lower potential; the resulting acyclic conserved flow decomposes as a sum of directed paths carrying total unit flow. All grounded vertices can be identified to one ground in this argument. Applying it termwise to complex sources gives \(|J_{\lambda,e}|\le\sum_v|\lambda_v|\).

For one direction with at least two distinct fixed positions let \(\delta>0\) be the smallest nonzero distance between fixed values and let \(M\) bound the modulus of those values. Define \(s_*\) as the smallest, over paths joining fixed vertices with different values, of the largest time on that path. The subgraph of edges with \(t_e<s_*\) has no connected component containing inconsistent fixed values; assign each such component a constant comparison potential equal to its prescribed fixed value if present, and zero otherwise. This comparison potential satisfies the fixed conditions. Its raw comparison flow \(j^*=t^{-1}B\bar z^{\,*}\) is supported on \(t_e\ge s_*\) and satisfies \(|j^*_e|\le 2M/s_*\). After subtracting the grounded correction \(t^{-1}B_bA^{-1}B_b^Tj^*\) one obtains the exact homogeneous \(J_x\). Each column of this correction operator is a unit dipole response. Thus \(\|J_x\|_\infty\le 2M(N+1)/s_*\).

Conversely, on a path attaining the bottleneck,
\[
\mathcal E=\sum_e t_e|J_{x,e}|^2
 \ \ge\ \frac{|z_f-z_g|^2}{\sum_{e\in\mathrm{path}}t_e}
 \ \ge\ \frac{\delta^2}{N s_*}.
\]
So \(\mathcal E\ge c\|J_x\|_\infty\) with \(c>0\) depending on the fixed data and the graph but **not** on the time region or cutoffs. If all fixed values of a direction are equal, its homogeneous current vanishes. The real part of the phase is \(-\sum_c\mathcal E_c+\Re\sum_c\lambda_c^T E_c z_{f,c}\); the harmonic extension is bounded by the maximum fixed modulus by the resistor maximum principle. Combining the bounds gives \(|e^\phi|\le C_0 e^{-c_0\|J\|}\) in the varying-fixed-data case, or a uniform bound on both the phase and \(J\) when there is no variation in any direction. Polynomial words can be absorbed by reducing \(c_0\). Here any fixed norm on the real and imaginary parts of the finite current list may be used. This is a pointwise statement on the physical conjugate slice even with complex sources; it does not require \(\lambda\) or \(J_\lambda\) to be real. It is not claimed uniform as distinct fixed values approach each other.

## 3. Area formula and individual limiting current branches

For each of the \(2^m\) choices \(\tau\), select either the real or the imaginary part of each \(\ell_i\) to form a real rational projection \(f_\tau(t)\in\mathbb R^m\). Expanding the complex exterior product gives the signed real projection Jacobians with constant factors \(i^{|\tau|}\), where \(|\tau|\) counts the imaginary choices. On a time face the free real coordinates are the \(m\) other Schwinger times. The map is locally Lipschitz on its positive-time interior. Use the usual area formula on compact exhaustions, splitting its Jacobian into signs. Critical or rank-deficient regions for a particular projection have zero Jacobian in that summand and are not counted as regular fibers. If the projection has rank below \(m\) everywhere, that entire summand is zero. For every output \(y\), the number of regular preimages has a uniform bound depending only on the rational degrees: clear denominators in \(f_\tau(t)=y\); nonsingular real preimages are isolated nonsingular complex solutions and bounded by the product of the degrees by Bézout. This bound also holds if there are additional singular or positive-dimensional complex components. It is uniform in face times and both cutoff parameters.

Let \(g(J)\) be the scalar word times exponential. The signed density in the projection's real output variables is
\[
\sum_{\substack{t:\ f_\tau(t)=y\\ \det D f_\tau(t)\ne0}}
           \operatorname{sgn}(\det D f_\tau(t))\, g(J(t)).
\tag{*}
\]
The absolute area-formula density (with absolute summands) is dominated by \(C_1 e^{-c_1|y|}\): absorb the polynomial and use \(|y|\le C(1+\|J\|)\), plus the finite multiplicity bound. In the bounded \(J\) case use a bounded function supported in a fixed output box instead. This proves absolute integrability on the upper open faces directly, and allows the absolutely integrated upper-face limit at fixed \(L\) by ordinary exhaustion. The same domination is uniform on lower faces.

For an individual lower face \(t_e=\varepsilon\), fix \(y\) and consider the family of regular preimages in \((\varepsilon,t)\), with the face inequalities. This is a semialgebraic family with finite fibers. One-dimensional semialgebraic cell decomposition over the \(\varepsilon\)-axis enumerates its points by finitely many continuous semialgebraic branches for \(0<\varepsilon<\varepsilon_y\); the Jacobian sign is constant on each. Every real or imaginary current coordinate along such a branch has an extended limit, by the one-variable semialgebraic monotonicity theorem. If any current diverges then \(g\to0\) by the exponential bound; otherwise use \(g\) of the finite limiting current vector in (*). Hence the limit exists pointwise in \(y\), and dominated convergence gives the oriented individual lower-face integral with this compactified signed-current interpretation. This does not discard fibers for which more than one edge collapses. For a fixed-fixed edge with unequal positions in any direction, its lower face instead vanishes exponentially: \(\mathcal E\ge |\Delta|^2/\varepsilon\), and half of the energy bound suffices to retain the current-area majorant.

For \(L\to\infty\) at the upper face \(t_e=L,\ 0<t_f<L\), reparameterize by \(1/L\). The regular fibers are again a finite rational semialgebraic family, now possibly escaping in time coordinates. The same one-variable branch argument determines extended limiting currents and the same t-independent majorant proves convergence. This proves the iterate and describes it by signed branches; it is not an interchange of the UV and infrared limits or a replacement by the ordinary projective local bulk kernel.

The standard technical inputs are the equal-dimension area formula (for instance Federer, Geometric Measure Theory, section 3.2), Bézout for the isolated nonsingular roots, and semialgebraic cell decomposition/monotonicity ([Basu–Pollack–Roy](https://doi.org/10.1007/3-540-33099-2)). For rational or real-algebraic sources, fixed positions and finite \(L\), the upper-face cutoff certificate can in principle be made effective. First bound the output tails by \(C e^{-cR}\) using the area estimate with half the exponential reserved for the area integral. In the bounded current region the near-boundary current graph has a semialgebraic frontier of smaller dimension than the graph; its projection into \(y\) has measure zero. For each projection the closures of the images of \(t_{\min}\le\varepsilon\) with currents bounded lie in a compact box and shrink to a subset of that frontier as \(\varepsilon\to0\). Quantifier elimination and progressively finer dyadic boxes covering those images yield a terminating volume-bound search. On the remaining positive-time compact region use validated cubature. This is not an implementation or a complexity bound.

## 4. Irreducible control: \(K_4\) with three fixed vertices

Take one holomorphic direction, the complete four-vertex graph with edges in lexicographic forward order, free vertex 1, and distinct fixed positions at vertices \(0,2,3\). Then \(m=6-1=5\) is the required face degree. For the lower face of a fixed-fixed edge the form vanishes identically: the omitted edge is the only one available for the integrated differential, but that edge has zero incidence at vertex 1. For a free-fixed star edge \(e\), fix \(t_e=\varepsilon\to0\). The free position approaches the fixed neighbor of \(e\), so each remaining edge \(f\) connects distinct fixed positions after contraction; let \(\Delta_f\) be its oriented difference in that contracted graph. The lower-face limit with no mark is
\[
(-1)^{N-1} B_{e,1}\,
e^{\lambda z_{\mathrm{neighbor}(e)}}\prod_{f\ne e}
                  \frac{e^{-|\Delta_f|^2/L}}{\Delta_f}.
\]
Adding \(k\) marks on a remaining edge \(f\) replaces its factor by
\(\Gamma(k+1,|\Delta_f|^2/L)/\Delta_f^{k+1}\). This follows by direct one-variable Gaussian elimination and then separate time integrations. Here the direct boundary substitution is valid: the energy from each other free-fixed edge and \(e\) is bounded below by a positive constant over \(t_f+\varepsilon\), hence over \(2 t_f\); the fixed-fixed edges give their own such bounds. Averaging these finitely many lower bounds provides a product exponential majorant, and the single Gaussian prefactor \(A^{-1}\le\varepsilon\) cancels the missing edge's heat singularity. This explicit lower limit is not used in the general proof.

Run: python -B subject/foundations/defects/check_general_holomorphic_uv.py

The replay independently computes literal upper and lower sums and verifies Stokes numerically at finite cutoffs; it also checks convergence of each literal lower face to the explicit contracted result, for the unmarked graph and a fixed-fixed edge current. The analytic proof, not finite quadrature, is the certificate of the generic limits.
