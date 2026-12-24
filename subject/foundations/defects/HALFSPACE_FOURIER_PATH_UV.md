# Normal Fourier sources on half-space paths

Keep the setup and orientations of [HALFSPACE_PATH_UV.md](HALFSPACE_PATH_UV.md), with a real projected momentum \(\kappa_i\) at every interior normal coordinate. In the uniform-edge convention the projection uses \(\cos(2\kappa_i u_i)\), since \(\chi_i=-1\). Assume that the two endpoint displacements have positive squared magnitude in each image channel:
\[
\rho_\sigma=|a-b|^2+(A-\zeta_N B)^2>0.
\]
This covers coincident tangential endpoints at distinct positive heights. No diagonal extension or contact prescription is asserted. Set \(D=N-1,\ H=N-2\).

## The signed Gaussian and all radial moments

Use the same \(\zeta_i=\prod_{e\le i}\sigma_e\) for each of the \(2^N\) image patterns. Switching the signed incidence to ordinary incidence now sends the source to \(k_i=\zeta_i\kappa_i\). The matching factors from edge signs and integration orientation still cancel, but the patterns with a given endpoint sign need not have identical values. Sum the following expression with coefficient \(2^{-(N-1)}\eta^{\#\{\sigma_e=-1\}}\).

For one pattern put
\[
R=A-\zeta_N B,\qquad
K=\sum_i k_i dp_i,\qquad
F(p)=\sum_{i,j}k_i(\min(p_i,p_j)-p_ip_j)k_j,\qquad
\Phi=C-\nu\cdot p+2i\sum_i k_i(A-Rp_i).
\]
The normal mean without sources is \(A-Rp_i\). The rooted Gaussian covariance for real coordinates is \(s(\min(p_i,p_j)-p_i p_j)/2\); completing the square with \(2ik_i\) gives the scalar factor \(s^{-1/2}e^{-R^2/s-sF(p)+2i\sum k_i(A-Rp_i)}\). Its remaining one-form is \(R\,ds/s-isK\). If \(\ell_c=\sum_i\lambda_i^c dp_i\), the radial component of the pushed-forward Schwinger form is therefore
\[
  \varsigma\,e^{\Phi-\rho_\sigma/s-sF(p)}s^{-3/2}\,ds\wedge
  \left( R\bigwedge_{c=1}^H\ell_c+
      i\sum_{c=1}^H(-1)^c\bar\Delta^c K\wedge
               \bigwedge_{d\ne c}\ell_d \right).
\tag{1}
\]
In the second term precisely one holomorphic row supplies \(ds/s^2\) and the real row supplies the angular form \(-is^{1/2}K\) after its scalar power. The purely angular selection may exist on the full angular simplex, but its pullback to the UV-limit **facets**, of dimension \(D-1=H\), is zero. Thus (1) is the radial part of the form, sufficient after the limit. At finite \(\varepsilon\), before taking the limit, the purely angular term must be kept for literal calculations on lower faces. The real covariance gives \(F(p)\ge0\).

Multiply (1) by \(\sum_{j=0}^M s^{-j} P_j(p)\) for any finite original holomorphic current word, using the holomorphic path formula. The positive \(\rho_\sigma\) gives domination exactly as in the zero-momentum case, also for the purely angular term before restriction. Hence the \(\varepsilon\downarrow0\) limit with \(L\) fixed is obtained by moving each lower face to \(t_e=0\). On each oriented angular facet perform the radial integral by substituting the following moment for \(s^{-j-3/2}e^{-\rho_\sigma/s-sF}ds\):
\[
\begin{split}
M_j(\rho,F,U)&=(-\partial_\rho)^j M_0(\rho,F,U),\qquad U=L/\max q,\\
M_0(\rho,F,U)&=\frac{\sqrt{\pi}}{2\sqrt{\rho}}\left[
 e^{-2\sqrt{\rho F}}\operatorname{erfc}\!\left(\sqrt{\rho/U}-\sqrt{FU}\right)
+e^{2\sqrt{\rho F}}\operatorname{erfc}\!\left(\sqrt{\rho/U}+\sqrt{FU}\right)\right].
\end{split}
\tag{2}
\]
The angular orientation of the inward UV boundary contributes \((-1)^D\) as above. The derivative is taken at fixed \(F,U\), not with respect to the external positions. Equation (2) follows by differentiating with respect to \(U\) and checking the vanishing limit as \(U\downarrow0\); differentiating with respect to \(\rho>0\) is justified by domination. At \(L=\infty\),
\[
M_0(\rho,F,\infty)=\sqrt{\pi/\rho}\,e^{-2\sqrt{\rho F}}.
\tag{3}
\]
This includes \(F=0\) by continuity. For fixed separated endpoints the radial integrand is bounded by \(s^{-j-3/2}e^{-\rho_\sigma/s}\) and the angular domain is compact. Thus (3) also gives the iterated \(L\to\infty\) limit. We do not claim the resulting angular integrals at nonzero normal momentum are always elementary.

## Exact nonzero two-edge control

Take \(N=2\), no holomorphic direction, \(A,B>0,\ A\ne B\), one projected real momentum \(\kappa\). The angular UV facets are the points \(p=0,1\), with \(F=0\). Averaging the two internal signs at each endpoint gives cosines, and at both endpoints \(\max q=1\). For each \(R\ne0\), its contribution at finite \(L\) is
\[
\sqrt{\pi}\operatorname{sgn}(R)\operatorname{erfc}(|R|/\sqrt L)
       [\cos(2\kappa A)-\cos(2\kappa B)].
\]
Add the \(R=A-B\) and \(R=A+B\) values with weights \(1,\eta\). In particular \(\eta=+1,\ A=1,\ B=1/2,\ \kappa=\pi/2\) gives exactly \(-2\sqrt\pi\) after \(L\to\infty\) in the reduced heat convention. The zero-momentum cancellation therefore does not extend to general real sources.

## Replay

Run: OPENBLAS_NUM_THREADS=1 python -B subject/foundations/defects/check_halfspace_fourier_path_uv.py

The checks compare eight scale integrals with direct quadrature, and compare both bare and marked three-edge examples on finite lower faces using each literal signed Gaussian and exterior cofactor separately. The direct method retains all terms before the cutoff limit; it is not obtained from the radial factorization.
