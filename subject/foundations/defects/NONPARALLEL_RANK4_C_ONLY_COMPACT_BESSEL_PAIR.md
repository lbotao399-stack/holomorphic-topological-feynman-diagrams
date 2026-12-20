# Compact projective Bessel reduction of the c=N-only z-segment pair

Use the exact signed pair formula and orientation of NONPARALLEL_RANK4_SINGLE_NEUMANN_C_SEGMENT_PAIR.md. This reduces the remaining six-time/two-position integral to six integrals on compact simplexes of dimension at most four. It gives a practical quadrature representation; the earlier enormous finite-frequency certificate remains the rigorous finite nonzero benchmark, and the numerical smoke test here is not an interval certificate.

## Four hol/real minors and one exact reflection selection

Index the six base edges in order \(b,X,Y,c,e,L\). Set \(a=(PQ+j(Q-P))/\Delta^2,\ b_*=-2P(P+j)/\Delta^2\) in the hol pair form \(J=a Z\wedge B+b_*Z\wedge C\). Work in log-time coordinates, so that each non-spatial real derivative offers factor \(-z_T/2\) rather than \(-z_T/(2T)\). Let \(g_i=(\partial_u z_i,\partial_w z_i)\). If the hol complement is the two slots I, those same slots must carry the real spatial factors. The sign of moving these two real spatial rows first cancels the sign of hol wedging the same I time slots first. With ascending I, the scalar slot factor is therefore \(J_{ij}\det[g_i;g_j]\prod_{k\notin I}z_k/16\). There are just four possible terms:
\[
\begin{array}{c|c}
I&J_{ij}\det[g_i;g_j]\\\hline
b,c & a\\
b,L &-a\sigma_L\\
c,e &a-b_*\\
e,L &-\sigma_L(a-b_*)
\end{array}
\]
The sum factors as \(z_X z_Y(z_L-\sigma_L z_c)[a z_e+(a-b_*)z_b]/16\). In particular **every direct L channel vanishes pointwise**, since \(z_L-\sigma_Lz_c=A(1-\sigma_L)\). This evaluation is of the oriented scalar before time integration, not a symmetry assumption about the full six-time kernel. For reflected L the result includes the image weight \(-1\), giving the common prefactor \(-2A/\pi\) after the \(16/\pi\) pair normalization. The Bessel calculation below therefore never requires the degenerate compatible Gaussian case.

## Beta lumping

Write the six conductances as \(g_i=1/t_i\), and use increasing positive Lebesgue measures after the six sign reversals in log time (net +). The six real heat scalar factors give \(\prod_i g_i^{-1/2}dg_i\). The extra \(g_b g_c g_e g_L\) from the hol denominator makes their four shapes \(3/2\) while x,y have shape \(1/2\). The remaining hol coefficient is \(1/\Delta\) times the bracket with coefficients a,b_* and is independent of the split between b,x,y when they have the same residual. Write \(P=P_++P_-\) where \(P_+\) is the sum for residual \(A-u\), \(P_-\) the sum for residual \(A+u\). Only the following three effective cases remain:
\[
\begin{array}{c|c|c|c}
(\sigma_x,\sigma_y)&\text{shapes for }(P_+,P_-)&\text{beta multiplier}&\text{image weight}\\\hline
(+,+)&(5/2,\text{absent})&2\pi/3&+1\\
(-,-)&(3/2,1)&\pi&+1\\
\text{opposite}&(2,1/2)&\pi&-1 .
\end{array}
\]
In the last row the two permutations have identical integrals, supplying the factor two to the elementary beta \(\pi/2\). The c,e,L shapes remain \(3/2\) each. Then there are just two e image signs, with weight \(\sigma_e\), and all conductance-shape sums equal seven. The compact simplex dimensions are three, four, four respectively.

## Gaussian and positive-scale transforms

Normalize the remaining conductances to \(g=r v\), \(r>0,\sum v_i=1\). For fixed simplex point let the residuals of these rows be \(h_i+\gamma_i\cdot(u,w)\): they are \(A-u\), possibly \(A+u\), \(A-w\), \(u-\sigma_e w\), \(A+w\) in that order. Set
\[
M=\sum_i v_i\gamma_i\gamma_i^\mathsf{T},\quad
m=-M^{-1}\sum_i v_i h_i\gamma_i,\quad
d=\sum_i v_i(h_i+\gamma_i\cdot m)^2>0 .
\]
Strict positivity is immediate from the simultaneous rooted residuals \(A-w\) and \(A+w\) with positive c,L conductances. Evaluate \(P,Q,j,\Delta,a,b_*\) at v throughout the remaining formula. For \(\kappa\in\{(p,q),(-p,q)\}\) let \(f=\kappa^\mathsf{T}M^{-1}\kappa/4>0\), and define coefficients \(C_j\), \(0\le j\le3\), by the Gaussian expectation
\[
\sum_{j=0}^3 C_j r^{-j}=
\mathbb E\left[z_X z_Y( a z_e+(a-b_*)z_b)\right]
\]
with complex mean \(m+iM^{-1}\kappa/(2r)\) and covariance \(M^{-1}/(2r)\). This is shorthand for the exact polynomial moment: the product of the three displaced means plus each mean times the covariance of the other two factors. There is no appeal to a complex probability measure. The centered Fourier Gaussian integration gives \(\pi\,e^{i\kappa\cdot m}e^{-rd-f/r}/(r\sqrt{\det M})\). Under common scaling, the Dirichlet measure supplies \(r^6\), \(\Delta^{-1}\) supplies \(r^{-2}\), and the coefficients a,b_* supply \(r^{-2}\); with the Gaussian prefactor the remaining power is \(r^1\). Thus the projective integrand after scale removal is the imaginary part of
\[
\frac{e^{i\kappa\cdot m}}{\Delta\sqrt{\det M}}
\sum_{j=0}^3 2C_j(f/d)^{(2-j)/2}K_{2-j}(2\sqrt{df}),
\]
where \(K_\nu\) is the modified Bessel function. This follows directly by substitution into its standard positive integral \(\int_0^\infty r^{1-j}e^{-dr-f/r}dr\). Multiply by \(-2A\) (the Gaussian pi cancels the slot prefactor pi), the beta multiplier and x/y and e image weights. Average over the two \(\kappa\)'s to obtain the cos/sin projection. The remaining simplex measure is the unnormalized Dirichlet density \(\prod v_i^{\alpha_i-1}dv\).

All formulas hold first on a compact simplex exhaustion; for each such compact set d and f are bounded away from zero and all Gaussian and scale integrations converge absolutely. The original real absolute quotient bound controls the full combined transform as the compact restrictions are removed; keep the Bessel polynomial sum together near the simplex boundary rather than assuming individual monomials have independent absolute limits there. This is a mathematically exact compact transform. Its numerical integration is potentially ill-conditioned near some corners because the coefficients are summed only after Bessel evaluation. The smoke checker uses scrambled deterministic-size Sobol cubatures as a diagnostic; variation between seeds is not a rigorous error bar.
