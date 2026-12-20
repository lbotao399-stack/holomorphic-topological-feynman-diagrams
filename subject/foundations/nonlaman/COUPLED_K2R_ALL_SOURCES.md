# Arbitrary-source compact integral for every coupled \(K_{2,r+2}\) in type \((2,0)\)

Let \(r\ge1\), with the two fixed degree-two terminals and oriented fibre convention of [the collinear family](COLLINEAR_K2R.md). The variables \(s_1,s_2,\omega,h,p_1,p_2,Q_0,W\) have the definitions in [the two-loop calculation](PURE_HOL_COUPLED_K23.md); set \(L=1-h\). Each collapsed connector ratio \(v_j\) ranges independently in \((0,1)\); its addition to the boundary sources is \(v_j\lambda_{w_j}\) at \(U\) and \((1-v_j)\lambda_{w_j}\) at \(V\). Put \(C_1=\lambda_U+\sum_j v_j\lambda_{w_j}\), \(C_2=\lambda_V+\sum_j(1-v_j)\lambda_{w_j}\) and use \(m_i=h(C_1+C_2)+L C_i/\omega_i\), where \(\omega_1=\omega\) and \(\omega_2=1-\omega\). Define \(d_i=[\bar z,m_i]\), \(X_j=(p_1-p_2)[\bar z,\lambda_{w_j}]\), \(Y_j=[m_1-m_2,\lambda_{w_j}]\). The scalar amplitude is the following integral over the \(r\) ratios and the four projective variables \(s_1,s_2,\omega,h\):

    (−1)^binom(r+2,2) ∫ W² (ω(1−ω))^(r+1) h^(r−1)/L^(r−1)
      × d_1d_2 exp[z·(p_1 C_1+p_2 C_2)] /(r−1)!
      × Σ_(S⊆{1,…,r}) (|S|+1)!/(R²Q_0)^(|S|+2)
            (∏_(j∈S) X_j)(∏_(j∉S) Y_j).

Derivation: first integrate each connector in position at fixed Schwinger parameters. Its effective inverse width has shape 1, and its angular numerator is the alternating bracket of the endpoint displacement with the connector source, evaluated at Gaussian-shifted antiholomorphic means. The \(r\) shape-1 widths combine to \(c^{r-1}dc/(r-1)!\), independent of the \(r\) path ratios. Relative to the coupled two-loop calculation, the extra power is \(c^{r-1}=[\rho h\omega(1-\omega)/L]^{r-1}\). The connector numerators multiply to \(\prod_j(X_j+Y_j/\rho)\), and the two outer brackets contribute \(d_1d_2/\rho^2\). Thus choosing \(k=|S|\) harmonic numerators leaves radial power \(\rho^{k+1}\), which integrates to the displayed factorial. This reduces algebraically to the previous \(r=1\) result. The fibre orientation adds the same once-per-pair permutation sign as above.

Uniform convergence for bounded source sets: \(d_1d_2\) costs at most a factor \(C/[\omega(1-\omega)]\). Moreover,
\[
m_1-m_2=L\big(C_1/\omega-C_2/(1-\omega)\big),\qquad p_1-p_2=L(s_1-s_2).
\]
Consequently the absolute value of each subset term is bounded, up to a source- and \(R\)-dependent constant, by
\[
W^2 h^{r-1}L[\omega(1-\omega)|s_1-s_2|]^k/Q_0^{k+2}.
\]
In the folded midpoint variables \(a,b,p\) and \(m=(1-p)a+pb\), the nontrivial part of this bound is
\[
\frac{h^{r-1}L(ab)^k(1-a)(1-b)
       [m+p(1-p)(1-a)(1-b)]}{m^{k+1}(1-Lab)^{k+2}}.
\]
As \(a,b,L\to1\), \(m\) stays bounded below and the numerator is \(O((1-a+1-b+h)^{r+1})\); the denominator has order \(k+2\le r+2\). Away from that corner use \((ab)^k/m^k\le1\) and \(p(1-p)/m\le1/(a+b)\), which is integrable on the two-cube even uniformly in \(p\). This proves local uniform absolute convergence of the Gaussian-first amplitude, and hence entire dependence on all independent sources for fixed distinct terminal positions on the physical conjugate slice. The result is a finite integral formula, not an elementary-period claim for arbitrary source Taylor coefficients.

Run `node subject/foundations/nonlaman/check_coupled_k2r_orientation.js` for 512 exact held-time orientation tests, of which 511 are nonzero. This checks the grouped angular determinant independently of the integration formula. Uniform convergence follows from the analytic estimates above.
