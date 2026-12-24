# All dimensions: convergent bare two-terminal scalar position amplitudes

## Statement and exact scope

Let \(X=\mathbb C^H\times\mathbb R^T\) with total **form** dimension \(D=H+T\ge2\), and use the closed heat convention of the pinned repository. Take a connected graph with two fixed separated terminals, \(m\ge1\) integrated vertices, and \(E\) bare edges (no marks, derivatives or modified kernels). Select the time differential on every edge and project to the scalar position coefficient, so
\[
(D-1)E=Dm.
\]
This is the two-terminal scalar condition, equivalently repository deficit \(D-1\), not deficit one unless \(D=2\). Fix orientations and the order of all heat times and fibre differentials. The resulting coefficient after the Gaussian-first position integration exists, has the finite compact projective formula below, and is entire in all independent holomorphic sources. Graphwise integration only; no collision-limit theorem, no statement for other form components or modified propagators, and no closed-period-basis claim.

There is an elementary necessary sparsity test, and graphs failing it have identically zero unintegrated angular coefficient. On an induced subset with \(n\ge2\) vertices and \(e'\) edges, require
\[
(D-1)e'\le Dn-D-1 \quad\text{when at most one terminal lies in the subset};
\qquad
(D-1)e'\le Dn-2D \quad\text{when both lie in it}.
\]
The absolute-convergence proof needs only necessity. The [parallel-drawing argument](PINNED_PARALLEL_RIGIDITY.md) separately proves generic angular sufficiency in every form dimension. Every graph passing this necessary test satisfies the compact absolute convergence result, whether or not the angular polynomial happens to vanish. In \(D=2\) [the pinned planar rigidity theorem](PINNED_RIGIDITY.md) gives exact sufficiency for generic unintegrated nonvanishing, and [the separate pure-topological \((0,2)\) Stokes proof](PURE_TOPOLOGICAL_ZERO.md) then supplies an additional integrated zero. In higher purely topological dimensions, [conditional two-edge collapse](DEGREE_TWO_COLLAPSE.md) gives the same Gaussian-first zero by a degree count. The [form-dimension-three coupled benchmark](D3_SQUARE_WITH_TAILS.md) shows that nonzero mixed and pure holomorphic amplitudes can instead have different leading degrees.

## Angular structure and projective formula

Put \(\alpha=H+T/2\), \(b=E-m\), and \(R^2=\sum_{j=1}^{H}z_j\bar z_j+\sum_{j=1}^{T}u_j^2>0\). Let \(c_e\) be inverse widths, \(L\) the internal grounded Laplacian, \(\Psi=\det L\), \(\Phi\) the full spanning-tree polynomial and \(S=\Phi/\Psi\) the terminal conductance. Let \(p\) be the harmonic voltage, fixed to 1 and 0 at the terminals. The antiholomorphic position means are \(p\bar z_j+L^{-1}\lambda_j\) in each holomorphic direction. The topological means are \(p u_j+\xi_j\), where the \(T\) centered real vectors are independent with covariance \(L^{-1}/2\). Retain the normalized Gaussian and the convention coefficients \(1\) for holomorphic and \(1/2\) for real position factors in the time-first angular form.

On each edge the time-first angular \((D-1)\)-form is a sum indexed by the omitted direction. Its summand contains all differentials on that edge except the omitted one, multiplied by the position difference in precisely that omitted direction (with its convention factor and wedge sign). Thus a contributing scalar expansion can be grouped into \(D\) incidence determinants: each direction uses exactly \(m\) edge-differential rows and omits the other \(b\) edges, yielding \(b\) positional factors in that direction. The factor in any omitted direction is a single real or antiholomorphic coordinate difference, not \(D-1\) factors.

Let \(A_{t,k}\) be the degree-\(t\) source and degree-\(2k\) centered real contribution of the signed angular coefficient, with the real Wick expectation taken. Set \(q=\alpha b-t-k\) and \(P_{t,k}=\Psi^E A_{t,k}\), a polynomial. Necessarily \(t\le Hb,\ 2k\le Tb\), and
\[
q=(Hb-t)+(Tb-2k)/2\ge0.
\]
The possible \(q=0\) term is zero identically: it has no harmonic factors, the terminal coordinates in that underlying angular polynomial are both zero, and dilation of the internal (convention-rescaled) positions lies in its angular kernel. Its Gaussian average is therefore zero too. The heat measure before angular factors is \(\prod_e c_e^{\alpha-1}dc_e\), the position Gaussian contributes \(\Psi^{-\alpha}\), and scaling all widths by \(\rho\) makes \(A_{t,k}\) scale by \(\rho^{-t-k}\). In each maximal-width chart the radial density is exactly \(\rho^{q-1}\) times \(\exp(-\rho R^2S)\). For each \(q>0\), the term of the compact projective amplitude is therefore
\[
\frac{\Gamma(q)}{R^{2q}}\int_{\mathrm{charts}}
e^{\sum_j z_j (p\cdot\lambda_j)}
\frac{\big(\prod_e c_e^{\alpha-1}\big)P_{t,k}}{\Psi^{E+\alpha-q}\Phi^q}.
\]
Here each of the \(E\) charts sets its maximal conductance to one and integrates all others over \((0,1)^{E-1}\). The sign and convention constants are in \(A_{t,k}\). With exact input data, [the certified binomial sector evaluator](CERTIFIED_TAYLOR_PERIODS.md) extends unchanged: the exponents are again integral or half-integral and the margin below is at least \(1/2\).

## Proof of the sparsity test

The angular \((D-1)\)-form on an edge is contraction of its coordinate volume by the convention-rescaled displacement. The common kernel of the \(D-1\) linear directions in that decomposable form consists of velocities parallel to that displacement. On a subset without terminals, \(D\) independent translations and the global convention-rescaled dilation annihilate its edge constraints, leaving rank at most \(Dn-D-1\) generically. On a subset with one terminal, fixing that terminal removes \(D\) columns, and dilation about it still annihilates the angular form. With both fixed, there are only \(Dn-2D\) available columns. If the edge wedge is overfull compared with the corresponding bound it is identically zero as a polynomial. Nongeneric coordinate coincidences cannot restore a polynomial that vanishes on the generic set. The rescaling of the coordinate components in the dilation is fixed by the heat convention and independent of all widths.

## Proof of absolute convergence

For a proper nonempty set \(J\) of weak edges, scale their widths by \(\tau\downarrow0\). Let \(d\) count strong graph components without terminals, and let \(\delta\) be 1 if the terminals lie in different strong components, 0 otherwise. Then \(\Psi\) has order \(d\) and \(S\) order \(\delta\), by spanning-tree minima (identify terminals to compute \(\Psi\)). The grounded inverse comes from \(L_0+\tau L_1\), with simple pole on the constants of strong terminal-free components. Therefore antiholomorphic source differences have orders bounded below by 0 on strong edges and \(-1\) on weak edges, and centered real differences have all finite-moment bounds of orders 0 and \(-1/2\) respectively. Harmonic voltages remain bounded by maximum principle. When \(\delta=1\), each strong component has constant limiting voltage, hence every strong harmonic edge has order at least 1.

If \(\delta=1\), distribute the radial \(S^{-q}\) cost as one power to each harmonic antiholomorphic factor and one-half to each harmonic real factor; this uses exactly \(q\). If \(\delta=0\), there is no radial cost. In both cases the worst strong factor has order 0, the worst weak omitted holomorphic direction costs 1, and the worst weak omitted real direction costs \(1/2\). This statement includes the Wick expectation by finite Gaussian moment bounds and Hölder.

For each of the \(D\) incidence determinants, the strong rows have rank \(m-d\). So it needs at least \(d\) retained weak rows. At most \(|J|-d\) weak edges can omit that particular direction; hence at most \(H(|J|-d)\) weak edges omit holomorphic directions. The total weak angular cost is bounded by
\[
[|J|+H(|J|-d)]/2.
\]
Together with the \(\Psi^{-\alpha}\) Gaussian factor and the raw edge width products plus measure, the tail margin is at least
\[
\alpha(|J|-d)-[|J|+H(|J|-d)]/2
=\frac{(D-1)|J|-Dd}{2}.
\]

Each terminal-free strong component contributes at least \(D\) to the deficit \(Dn-(D-1)e'\), with at least \(D+1\) if nonsingleton. The same bounds apply for a component containing exactly one terminal; for one component containing both the deficit is at least \(2D\). The graphwide deficit in this counting is \(2D\) (separate from the repository's form-degree deficit), so the sum of component deficits minus \(2D\) equals \((D-1)|J|\). Thus the margin is positive if \(\delta=1\), since some strong component is nonsingleton (\(J\) is proper). If \(\delta=0\), equality forces all ungrounded components to be isolated vertices and the grounded component containing both terminals to be saturated.

In this borderline case the angular top form on the strong rows uses just the grounded-component columns, with exactly as many row degrees as those columns; after extracting them the weak angular top form uses exactly \(Dd=(D-1)|J|\) differential degrees of the isolated vertices. Thus each coordinate direction is retained exactly \(d\) times, and omitted exactly \(|J|-d\) times among these weak edges. Multiply antiholomorphic position coordinates by \(\tau\) and real ones by \(\tau^{1/2}\) in the weak polynomial. This scales that entire weak coefficient by \(\tau^{\alpha(|J|-d)}\), exactly its previous worst cost at equality. The scaled positions on the grounded component tend to zero with \(O(\tau^{1/2})\) error in all finite moments; scaled positions on isolated vertices are bounded in moments. Setting the scaled grounded positions to zero makes the weak coefficient vanish by its angular dilation kernel, for any realization of isolated positions. Multilinearity and bounded moments give an extra \(O(\tau^{1/2})\) gain when those grounded scaled positions are restored. The strong block has bounded moments, and one may introduce auxiliary source/noise parameters to project this estimate to each coefficient \(A_{t,k}\). Thus every proper tail margin is at least \(1/2\).

Finally, factor denominator tree monomials in each sector sorted by width. A greedy tree simultaneously attains the minimum powers on the nested tails in each tree polynomial (with or without terminal identification). One-tail weak limits for generic positive remaining widths determine the true polynomial numerator valuation on that subset. Consequently each sector is bounded by a product of successive-ratio powers with positive margins simultaneously. The phase is uniformly bounded on compact source sets because the harmonic voltages lie in \([0,1]\). This proves absolute convergence and locally uniform entirety in the Gaussian-first convention. It makes no assertion about absolute convergence before performing the position Gaussian.

## Small higher-dimensional rank census: finite tests

Apply the necessary count to every unordered terminal orbit on the first few connected simple graph sizes allowed by the scalar condition. For every surviving orbit, the replay builds the original pinned parallel-direction constraints with explicit generic integer positions: for an edge displacement (w), choose a nonzero pivot coordinate (i) and impose \(w_i\Delta v_j-w_j\Delta v_i=0\) for each \(j\ne i\) (convention weights can be absorbed by invertible column scaling). An exact full-rank witness modulo 65521 certifies the determinant is not identically zero over characteristic zero. Failed sparsity is an analytic zero certificate, and the finite witness checks are not a proposed general higher-dimensional sufficiency theorem. At total form dimension 3 with 6 vertices: 13 topologies, 112 unordered terminal orbits, 106 angular zeros and all six remaining with generic rank witnesses. At form dimension 4 with 8 vertices: 89 topologies, 1,574 terminal orbits, 1,564 angular zeros and ten rank witnesses. Each of form dimensions 3, 4, 5 has one tree-level survivor orbit, the terminal path, as also follows directly from the internal-leaf obstruction.

Run `node subject/foundations/nonlaman/check_scalar_all_dimensions.js` to reproduce the finite exact-rank controls. The proof of convergence uses the stated necessary sparsity bounds and does not assume a general higher-dimensional rigidity theorem.
