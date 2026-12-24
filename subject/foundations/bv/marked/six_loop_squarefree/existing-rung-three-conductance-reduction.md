# Exact three-conductance reduction for the two existing-rung probes

This computes two inner Schwinger integrals exactly and bounds the function class of a third, for both target-list entry 9 probes. The unrestricted outer integral and the finite-cutoff-to-contact exchange remain open. No complete six-loop amplitude, sign, or period-class claim follows.

## Geometry, normalized Gaussian expression, and pole bound

Use the ordered five-core edges 01, 02, 03, 12, 14, 26, 35, 36, 45, 46, 56, root 6, marked edge 36 (index 7), normal on edge h=03, oriented 0→3. The two tests are \(z_1 z_4 z_5 z_0(z_0+z_3)\) and \(z_1 z_2 z_5 z_0(z_0+z_3)\). Their exact first-ear peel has normalized sign plus (see the separate local reduction note). Let \(b_i\) be the incidence row in six rooted coordinates. Set \(s_{36}=1\), \(L=\sum_i s_i b_i b_i^{\mathsf T}\), \(U=\det L\), \(C=L^{-1}\). The real displacement covariance is \(C/2\); the complex \(z,\bar z\) pairing is \(C\). Extract the \(2^{-3}\) of three real pairings when defining \(W(C)\), the signed Wick polynomial of degree eight in \(C\). For its signed coefficients, choose five of the ten nonmarked edges supplying \(du\), all others supplying \(d\bar z\), with the marked \(d\bar z,du\) inserted in canonical slot. The exact 12-by-12 paired-basis determinant enumerates 48 nonzero choices, 24 of each sign. The real Wick variables are the five \(u_e\) from \(d\bar z\) edges and the normal's \(u_h\), the complex ones consist of the five source factors and five \(\bar z_e\) from \(du\) edges. The replay constructs this determinant independently of floating point.

The normalized fixed-marker measure is
\[
-\frac1{8\pi^2}\,s_h\,\prod_{j\notin\{36,h\}}s_j^{1/2}\,
      U^{-3/2}W(C)\prod_{j\ne36}ds_j.
\]
The factor calculation: ten \( \sqrt\pi/4\) propagator coefficients, selected sign \((-1)^7\), marked density \(-\pi^{3/2}\pi^{-3/2}e^{-r_{36}^2}\), \((-2i)^6/(i^6\pi^{23/2})\) real/holomorphic orientation and normalization, nine Schwinger \(2/\sqrt\pi\) factors and one \(1/\Gamma(2)=1\) due the normal's \(r^{-1}\), and \(\pi^9 U^{-3/2}\) from 18 Gaussian variables. These give \(1/(32\pi^2)\); multiply by \((-2)^5/2^3=-4\). This identifies the fixed-marker Gaussian expression. Identifying its fully unrestricted outer integral with the original local contact requires the separately deferred regulator exchange.

At a generic simple zero of \(U\), inverse residue has rank one. Alternatively along a single conductance use exact Sherman–Morrison, with the rank-one term linear in \(Y=(1+s_h d)^{-1}\). The singular Gaussian component is one real variable and one complex variable times the same vertex vector. For any realization, the F slots drawing on this component lie in a single common anti covector subspace of dimension six, and this subspace already meets the two marked rows in at least one dimension. At most five such F slots can contribute to the determinant. Add the five source factors and the single real normal numerator: at most eleven factors can come from the rank-one Gaussian; Wick forces even total, at most ten, giving a pole at most five. Hence the degree-eight Wick numerator has at least three exact \(U\) factors (localize at each divisor of the squarefree Kirchhoff polynomial). For these two probes order five is attained on five explicit exact one-edge slices, by the pole replay. The same argument for bare even loop number \(L_{\rm loop}\) gives numerator divisibility by \(U^{L_{\rm loop}/2}\), irrespective of any final period-class conjecture.

## Exact h and 01 integrations

Hold the others fixed. For the h-deleted matrix, let \(d\) be the resistance along h. Sherman–Morrison gives \(C=C_0+Y C_1\), with h displacement annihilated by \(C_0\). Thus \(W=\sum_{k=1}^5 W_kY^k\), with no constant because the real normal numerator vanishes at \(Y=0\). After factoring the h-deletion determinant, the exact h integral sends
\[
 W_k\ \longmapsto\ d^{-2}W_k\,B(2,k-\tfrac12)
   =\frac{4d^{-2}W_k}{4k^2-1}.
\]
Choose e=01. Let \(A\) be the determinant after deleting h,e; \(d_e,d_h,g\) the two self and one mixed transfers on that deletion. Set \(t^2=s_e d_e/(1+s_e d_e)\), \(\rho=g^2/(d_e d_h)\). After updating e, \(d=d_h(1-\rho t^2)\), and the covariance entries at each \(Y\)-degree are polynomials of degree at most two in \(t^2\) divided by \(d\). Including the h beta factor and e measure yields
\[
 2(A d_e)^{-3/2}d_h^{-10}
   \frac{t^2 P(t^2)}{(1-t^2)(1-\rho t^2)^{10}}\,dt.
\]
Here \(P\) is the beta-weighted polynomial of degree at most 16 obtained from eight Wick covariance numerators. At \(t=1\) both updated covariance terms annihilate e, so its F displacement vanishes, and \(P(1)=0\) exactly. The remaining integrand is rational with poles off the interval. For \(\rho\ne0\) expand the polynomial in \(1-\rho t^2\); the elementary integrations reduce to rational terms and \(\operatorname{atanh}(\sqrt\rho)/\sqrt\rho\) by
\[
 J_j=\frac{(1-\rho)^{1-j}}{2(j-1)}
       +\frac{2j-3}{2(j-1)}J_{j-1},\quad
 J_1=\operatorname{atanh}(\sqrt\rho)/\sqrt\rho.
\]
The zero-transfer case is polynomial. At the rational fixed slice \(s_j=1+(j\bmod5)\) with selected mark 36 fixed at 1 (except integrating h,e), \(A=6770,d_e=963/1354,d_h=8321/6770,g=903/1354,\rho=453005/890347\). Both \(P\) have degree 12 (digests b4107559b6025bf9297a5a6ce920730e3ef2c525c4d01a461b44f79aed16ec11 and 480a8aa8c59bf0aa250e785bf07352b13a8f0b027816348da6e9aec04b7290cf). Both \(\operatorname{atanh}\) coefficients are nonzero. The exact pair of local Schwinger integrals without the common amplitude prefactor and outer factors is \(4.07828009429189918\cdot10^{-11}\), \(2.64723233294850177\cdot10^{-11}\). Independent two-dimensional quadrature, using raw covariance and a Ryser permanent instead of the holomorphic Wick recursion, agrees at order 20 to \(4\cdot10^{-25}\). A high-precision check on the rationalized integral agrees to \(10^{-65}\).

## Ordinary third conductance 14 leaves only genus-zero inner functions

Take \(s=s_{14}\) as third variable. In the preceding formulas \(A\) varies affinely, and \(D_h=A d_h,D_e=A d_e,G=A g\) are affine in \(s\). This follows by determinant/adjugate rank-one update. The rational h,e channel, after including the \(s^{1/2}\) measure, has only radical \(\sqrt{sD_e}\) in its prefactor up to rational functions. The atanh channel has only prefactor radical \(\sqrt{sD_h}\), because \(J_1\) introduces \(\sqrt{D_hD_e}/G\); its argument is \(G/\sqrt{D_hD_e}\) (the sign of \(G\) cancels in the quotient). These two radicals are simultaneously rationalized: write \(D_j=a_j+b_js\), \(u=\sqrt{D_h/s}\), \(v=\sqrt{D_e/s}\). They satisfy the conic \(a_eu^2-a_hv^2=a_eb_h-a_hb_e\); parametrize with lines through an algebraic point, with the identical-square/degenerate case obtained directly. The atanh is half a log of a rational function in that parameter. Integration is therefore rational integration and rational times log-rational integration, using algebraic coefficients, logs, and classical dilogarithms at algebraic arguments for fixed positive outer data. The bound is for the inner operation only; no claim about the seven remaining integrations.

For these three inner directions Fubini is absolute at fixed positive remaining conductances even before Wick. Their deletion leaves a connected graph, their three incidence rows are independent, and the Kirchhoff determinant has a positive lower bound proportional to \(\prod_{j=h,e,14}(1+s_j)\) with remaining variables fixed. Real and holomorphic Gaussian variance along each such displacement is \(O((1+s_j)^{-1})\); the F rows contribute at least a square root suppression for each, with an additional square root for the normal on h. By Gaussian moment Hölder this gives integrable \(O(s_j^{-3/2})\) tails independently in the three directions, and fixed-graph bounded covariance near their finite zero faces. This does not prove absolute outer Fubini or finite-regulator exchange.

Replays: the sibling .py needs SymPy/NumPy/mpmath, and the sibling -pole.py needs SymPy. They run without network or a repository checkout.
