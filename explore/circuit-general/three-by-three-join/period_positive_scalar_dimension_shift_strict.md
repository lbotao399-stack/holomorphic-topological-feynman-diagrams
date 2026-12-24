# Positive scalar dimension shift preserves every strict projective cut

This is a positivity and convergence formulation of the scalar parametric dimensional recurrence, not a priority claim for dimension shifts. The underlying first-Symanzik insertion is already in [Tarasov (1996), equations (3)–(7)](https://arxiv.org/pdf/hep-th/9606018#page=3), where it is written using mass derivatives. Here the same mechanism is used with Gamma factors made explicit and the strict cone checked term by term.

Let \(G\) be a connected graph of loop degree \(L\), with Schwinger powers \(\alpha_e>0\) and \(\sum_e\alpha_e=qL\). Define its Gamma-unweighted simplex period
\[
 P_q(\alpha)=\int_{x_e>0,\;\sum x_e=1}
     \frac{\prod_e x_e^{\alpha_e-1}}{U_G(x)^q}\,d x,\qquad
 U_G(x)=\sum_{T\ {\rm spanning\ tree}}\prod_{e\notin T}x_e,
\]
where the simplex measure is the same for every term. Assume it converges absolutely. For any nonnegative integer \(d\), let \(c_{\kappa}=[x^\kappa]U_G(x)^d\). Then
\[
 P_q(\alpha)=\sum_{\kappa}c_{\kappa}P_{q+d}(\alpha+\kappa).
\]
The equality is pointwise before integration: multiply by \(U_G^d/U_G^d\). It has positive integer coefficients \(c_\kappa\) and preserves the same graph topology. The power sum is \((q+d)L\) since \(|\kappa|=dL\). Every descendant integrand multiplied by its positive coefficient is pointwise at most the original integrand, so no analytic continuation or cancellation of divergent terms is required. If a normalized physical convention includes \(1/\prod\Gamma(\alpha_e)\), replace \(c_\kappa\) by \(c_\kappa\prod_e\Gamma(\alpha_e+\kappa_e)/\Gamma(\alpha_e)\), along with any declared dimension normalization. For positive integer \(\alpha\) these ratios are rising-factorial integers.

For a proper edge subset \(S\), let \(h(S)=|S|-\operatorname{rank}(S)\). Every spanning tree intersects \(S\) in at most \(\operatorname{rank}(S)\) edges, so every cotree monomial has at least \(h(S)\) factors from \(S\). Thus \(\kappa(S)\ge d h(S)\) for every nonzero coefficient. Every strict projective cut margin is preserved, or improves:
\[
 (\alpha+\kappa)(S)-(q+d)h(S)\ge \alpha(S)-q h(S)>0.
\]
Each \(\kappa_e\le d\), so an original bound \(0<\alpha_e<q\) still gives \(0<\alpha_e+\kappa_e<q+d\). The position-dual powers \(\beta_e=q-\alpha_e\), when applicable under the project's Fourier normalization, change to \(\beta_e+d-\kappa_e\) and remain positive.

The same proof works for a fixed excess \(\lambda=\sum\alpha-qL\) with a second-Symanzik factor, writing the Euclidean simplex integrand as \(x^{\alpha-1}U^{\lambda-q}\mathcal F^{-\lambda}\) (and the common \(\Gamma(\lambda)\) if applicable). \(\lambda\) and the external kinematic polynomial are fixed by the lift; in an absolutely convergent Euclidean positivity chamber, each descendant is still dominated. This is a statement about scalar parameter periods, not a relation of full holomorphic/topological tensor amplitudes or an RG trajectory.

In this precise sense the \(\mathbb Q\)-linear span of strict positive-integer scalar periods on a fixed topology is nested under increasing integer half-dimension. The earlier local positive star lift is the analogous position-parameter construction in which the inserted polynomial is the simplex linear form equal to one; it is especially effective for exact master realizations after angular projection.

As a finite control, the 16 K4 cotrees and their 256 ordered pairs preserve every proper edge-cut margin for the strictly convergent all-unit q=2 integrand. For the triangle, the exact projective simplex integral is 1/2 at q=3 with unit powers, and its nine ordered quadratic cotree insertions at q=5 give the same exact total.
