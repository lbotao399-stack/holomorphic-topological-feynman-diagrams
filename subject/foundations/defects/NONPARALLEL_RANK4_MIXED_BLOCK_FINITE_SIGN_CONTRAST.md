# Full finite three-wave sign reversal in the opposite-block mixed graph

Use the actual mixed two-block assignment of the [mixed three-wave calculation](NONPARALLEL_RANK4_EXACT_MIXED_THREE_WAVE.md), not the single-e Neumann graph. Let B=N on \(b,a_1,d_1,a_2,d_2\), C=D on \(c,e,a_3,d_3\). Take the admissible real waves \(F(u)=\sin(pu)\), \(G(w)=\cos(qw)\), and \(\cos(kz)\) with dimensionless frequencies
\[
P=Ap=\pi/2,\qquad Q=Aq=4\pi .
\]
With both held fixed, vary the independent z wave between the practical, nonzero values \(R=Ak=2\pi\) and \(R=3\pi\). The full normalized signed boundary period satisfies
\[
\boxed{K(\pi/2,4\pi,2\pi)<-\pi^2/8,\qquad
K(\pi/2,4\pi,3\pi)>+\pi^2/8.}
\]
In each case all three site-frequency magnitudes are distinct. Thus a zero in the R direction is crossed at some \(R\in(2\pi,3\pi)\); no uniqueness or precise crossing location is asserted. This is a finite-frequency sign result for the **whole** period, not a sign of a local quotient or of an asymptotic coefficient. The analytic bound applies without any numerical quadrature error assumption.

## The exact contribution being bounded

The two-block exact formula (including the e singleton's real split slot) is
\[
K=\pi^2 F(A)G(A)[-4\cos R/9+2U(R)/3]+E .
\]
The e contribution \(E\) is fixed by inward normal orientation and opposite labels C=-1. With \(D_\pm=(A\mp u)^2+h\), \(L_B=(A-u)/\sqrt{D_+}+B(A+u)/\sqrt{D_-}\), \(s\) the retained z split and \(\ell=s-\tfrac12\), it is
\[
E=-\frac{C A\pi^2}{2}\int du\,dh\,ds\ 
 \frac{F(u)G(u)L_B^2}{(D_+D_-)^{3/2}}
 \left[h\ell T_C-\frac{h^2}{2}(\ell^2+\tfrac16)J_C\right].
\]
The ordinary and real-split folds \(T_C,J_C\) are the two damped image sums of the earlier three-wave theorem. In particular \(J_C\) contains the factor \(k/(2\sqrt{D_\tau})\) with a split sine. This full e term is not assumed to vanish; the other candidate normal groups are already included in the atomic formula by the label/parity exhaustion calculation.

## Separation from the exact magnitude of the e singleton

For any real R and bounded profiles \(|F|,|G|\le1\),
\[
|E|\le\pi^2\left(\frac5{24}+\frac{7\pi}{135\,\mathrm e}\right).
\]
To prove the bound, use the exact half-square coordinates
\[
\xi=\frac{A-u}{\sqrt{(A-u)^2+h}},\qquad
\eta=\frac{A+u}{\sqrt{(A+u)^2+h}}.
\]
They transform \(Ah(D_+D_-)^{-3/2}du\,dh\) into \(d\xi\,d\eta\) on \([-1,1]^2\cap\{\xi+\eta>0\}\), and \(L_B^2=(\xi+B\eta)^2\) has integral \(4/3\) for either B. The trigonometric factors have modulus at most one. Crucially the ordinary term satisfies \(|T_C|\le|\xi|+|\eta|\), rather than bounding both residual factors by one separately. Since integrals of these square weights over the half-square are half those over the full square by simultaneous negation,
\[
\int_{\rm half}(\xi+B\eta)^2(|\xi|+|\eta|)\,d\xi\,d\eta=\frac53 .
\]
Together with \(\int_0^1|\ell|ds=1/4\), this gives \(|E_{\rm ordinary}|\le5\pi^2/24\).

For the real-split term put \(a_s=\sqrt{s(1-s)}\), \(r_\tau=|k|\sqrt{D_\tau}\). Now keep the exact half-square weight \(h/D_\tau=1-\xi_\tau^2\), where \(\xi_+=\xi,\xi_-=\eta\):
\[
h|J_C|\le \frac12\sum_\tau (1-\xi_\tau^2)r_\tau e^{-a_s r_\tau}
\le\frac{(1-\xi^2)+(1-\eta^2)}{2\mathrm e\,a_s}.
\]
These weights must not be thrown away if proving a useful sharp contrast. Their weighted half-square integral and exact split integral are
\[
\int_{\rm half}(\xi+B\eta)^2[(1-\xi^2)+(1-\eta^2)]\,d\xi\,d\eta=64/45,\qquad
\int_0^1\frac{\ell^2+1/6}{a_s}ds=\frac{\pi}{8}+\frac{\pi}{6}=\frac{7\pi}{24}.
\]
Thus the absolute split contribution is at most \((\pi^2/4)(64/45)(1/(2\mathrm e))(7\pi/24)=7\pi^3/(135\mathrm e)\). The \(1/6\) from the two unsourced hol split variances is included. These bounds also prove absolute integrability of the two terms independently for all finite R, not just the chosen phases. A removable endpoint at \(a_s=0\) is covered by the integrable \(1/a_s\) bound.

For the independent return factor,
\[
|U(R)|\le\int_0^1e^{-2|R|\sqrt{s(1-s)}}ds\le 2/R^2\qquad(R\ne0).
\]
Split at s=1/2, use reflection symmetry and \(\sqrt{s(1-s)}\ge\sqrt{s/2}\) on the lower half, extend to infinity, and integrate with variable \(\sqrt s\). At R=2π and R=3π, the atomic term magnitude divided by \(\pi^2\) is therefore at least \(4/9-1/(3\pi^2)>11/27\), negative at 2π and positive at 3π. The two cases have \(F(A)G(A)=1\). Finally
\[
\frac{11}{27}-\left(\frac5{24}+\frac{7\pi}{135\,\mathrm e}\right)>\frac18
\]
using \(\pi>3,\pi<22/7,\mathrm e>8/3\); the rational checker evaluates the strict margin. This gives the boxed rigorous signs. Continuity at finite frequencies follows directly from bounded profiles in the joint-exhaustion absolute measures, so the intermediate zero follows by continuity.

The analytic argument also applies to the opposite assignment B=D,C=N, with \(P=\pi/2,Q=5\pi/2\) and the required odd w sine instead of the cosine, since the half-square weighted moments are independent of B. Here too all three frequency magnitudes at each endpoint are distinct. This optional second labeling uses exactly the same strict finite bound, not numerical extrapolation.

## Independent original quotient profile check

The numerical checker compares two independent variables and integration paths for the nontrivial e singleton, keeping the admitted physical profiles throughout. The first path uses the five original Schwinger totals b,c,X,Y,Z and z split v, the Gaussian z expectation centered at \((1-v)A+v\tau u\), and its first centered moment. It sums the eight ear image alternatives directly in conductance variables, using shapes \((3/2,3/2,1/2,1/2,1/2)\) at b,c,X,Y,Z; the common radial conductance is Gamma-sampled after the Gaussian heat exponential, **without** the Laplace h or half-square map. At fixed shape cosines a typical raw factor is
\[
d_Xd_Y \exp[-k^2v(1-v)/(4r\theta_Z)]\left[\ell d_Z\cos(km_\tau)-(\ell^2+1/6)\frac{k}{2r}\sin(km_\tau)\right],
\]
with \(r\) the total conductance, \(\theta_Z\) its Z fraction and \(\ell=v-1/2\). This is exactly the original physical profile convolution including the real split slot. The independent path samples the Laplace-eliminated half-square formula. Sobol cubatures are diagnostics of the sign/normalization reduction; variation between replicates is not used as an error certificate. The strict \(\pi^2/8\) margins rely exclusively on the analytic inequalities above. These are boundary Schwinger periods, not physical counterterm amplitudes.

[Exact inequalities replay](check_mixed_block_finite_sign_contrast.py) · [Independent Schwinger and half-square quadratures](check_mixed_block_finite_sign_contrast_numerics.py).

