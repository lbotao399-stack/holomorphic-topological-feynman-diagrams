# Marked holomorphic paths, including coincident endpoints

This strengthens [the separated path calculation](SEPARATED_PATH_UV.md): for the pure holomorphic \(N\)-edge path in \(\mathbb C^{N-1}\), every finite original current word has a finite-cutoff formula and both cutoff limits through coincidence. Use the same fixed-vertex and inward heat-box conventions. This concerns the specific scalar UV-face integral with fixed endpoint differentials set to zero. It is not an assertion about a renormalized operator contact distribution or its scheme dependence.

## Shift identity

Give each edge an independent holomorphic displacement \(\xi_e\), leaving every barred position unchanged, by substituting \(z_{e-1}-z_e+\xi_e\) for the holomorphic difference in the scalar heat exponential. The wedge factors contain only the barred differences and the barred edge currents \(J_e^c=(\bar z_{e-1}^c-\bar z_e^c)/t_e\). Thus \(-\partial_{\xi_e^c}\) inserts \(J_e^c\). For positive \(\varepsilon\) all differentiations commute with the Schwinger and spatial integrations by Gaussian domination, locally uniformly in the complex shifts.

Set \(U_i=\sum_{e\le i}\xi_e\). The algebraic change \(w_i=z_i-U_i\), together with keeping the barred variables independent, removes all edge displacements. It changes the holomorphic endpoint from \(b\) to \(b-U_N\), leaves \(\bar b\) unchanged, and supplies the constant source factor \(e^{\sum_i\lambda_i\cdot U_i}\). This equality of Gaussian integrals need not be interpreted as a contour deformation: on every finite-time Gaussian use
\(\int e^{-z^T A\bar z+\alpha^T z+\beta^T\bar z}\,d\mu=(\det A)^{-1}e^{\beta^TA^{-1}\alpha}\) with the source \(\beta\) and constant term completed by \(U\); the two sides coincide algebraically. In the path formula the substitutions are
\[
\Delta_{\mathrm{hol}}=\Delta+U_N,\quad
\bar{\Delta}_{\mathrm{bar}}=\bar\Delta,\quad
\rho'= (\Delta+U_N)\cdot\bar\Delta,\quad
C'=C+\sum_i\lambda_i\cdot U_i,\quad
\nu'_i=\lambda_i\cdot(\Delta+U_N).
\]
The form identity and Stokes still hold: the directional form is exact divided by \(\Delta^c_{\mathrm{hol}}\) on the dense set where this factor is nonzero, and closure extends to all complex shifts by continuity. No positivity of the shifted bilinear \(\rho'\) is assumed or needed in the finite box.

## Upper-face evaluation and uniform cutoff exchange

On an upper chamber with \(m=q_j=\max q\), \(s=L/m\ge L\). The coefficient of the upper form is the one in the unshifted finite-box formula, replacing just the exponent by \(C'-\nu'\cdot p-\rho'm/L\). The determinant is unchanged since it involves only \(\bar\Delta\). The marked evaluation therefore multiplies the unweighted upper-face integrand by the requested powers of
\[
j_{e,c}(p)=\sum_i\lambda_i^c(p_i-\boldsymbol 1_{e\le i})
                     +\bar\Delta^c\,m/L .
\tag{1}
\]
This is the current insertion with the original normalization; it is a polynomial of degree one in \(p\) on a chamber. The angular domain is the same finitely many truncated simplices as in the unweighted evaluation.

Fix \(L>0\) and a compact set of complex shifts and physical endpoint/source data. The affine exponent and all its shift coefficients are uniformly bounded on the upper angular simplex since \(0\le p_i,m\le1\) and \(s\ge L\). The determinants and any fixed marking polynomial are bounded as well, with no inverse endpoint displacement. At \(\alpha=\varepsilon/L\downarrow0\) each chamber's excluded volume is \(O_N(\alpha)\), by the explicit truncation ratios in the path formula. Thus every fixed shift derivative has a uniform \(O(\alpha)\) cutoff error on such compact data; this proves interchange with the UV limit even at \(\Delta=0\). For \(L\ge L_0>0\) these bounds can be uniform in \(L\). The same integrands and their fixed derivatives converge uniformly with error \(O(1/L)\) after dropping the \(m/L\) terms, so the subsequent infrared limit and fixed shift derivatives commute as well. This proves the corresponding result for the actual sequence of scalar box-face integrals at coincidence, without imposing a diagonal distributional prescription.

Finite evaluation with a word amounts exactly to a confluent divided difference on each chamber. For the affine exponent with vertex nodes \(f_i\) and barycentric weights \(\theta_i\) on a standard simplex, a monomial \(\prod_i\theta_i^{b_i}\) replaces the exponential divided difference by
\[
\prod_i b_i!\;\exp[\underbrace{f_0,\ldots,f_0}_{b_0+1},\ldots,
                   \underbrace{f_H,\ldots,f_H}_{b_H+1}].
\]
This identity follows by splitting each original barycentric weight into \(b_i+1\) weights and integrating the internal simplex over their total. The polynomial in (1) supplies the monomials, and the original chamber Jacobian is unchanged. This also avoids subtractive near-coincidence differentiation in numerical checks.

After \(L\to\infty\), (1) is just its angular term and the determinant becomes \(\det\Lambda\). The marked formula is thus the ordered simplex integral of the exponential times these angular current polynomials, with the previous fixed sign. At coincident endpoints the exponential is constant in angles even for arbitrary sources. For example \(N=2,\ a=b=0,\ \lambda=1\) gives
\[
K(J_1^rJ_2^s)=(-1)^r\frac{r!\,s!}{(r+s+1)!}.
\]
For \(N=3,\ a=b=0,\ \Lambda=1_{2\times2}\), the word \(J_{2,1}(J_{2,2})^2\) (one-based indices) gives \(-1/60\): the angular word is \(p_1(p_2-1)^2\) and the fixed orientation sign is negative. These statements describe finite moment limits, not distributional contact coefficients.

## Replay

Run: python -B subject/foundations/defects/check_marked_separated_path_uv.py

The independent route integrates the literal marked lower-face Gaussian cofactors without shifting sources. It agrees with the upper-face confluent formula for four finite boxes including complex and coincident endpoint data, multiple powers, and interior-edge insertions. The replay also checks five exact coincident UV-moment values.
