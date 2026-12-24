# Certified complete v-dominant outer slice, at R=64

The exact normalized entry-10 coefficient restricted to the domain
\[
2\le\xi_u\le4,\quad |\eta_u|\le\tfrac12,\quad |v|\ge64
\]
and both full direction spheres lies in \([5.0529485,5.4738081]\,10^{-6}\). This is the whole stated slice, not just its leading radial coefficient. It does not certify the sign or value of the full graph.

## Taylor engine and normalization

In the v-dominant chart put \(t=1/|v|\), \(n=v/|v|\), \(C=n\cdot p\), \(D=n\cdot u\), \(b_t=\sqrt{1-2Ct+t^2}\), \(P_t=1+t+b_t\), \(l=Ln\), \(q=Lp\). Use \(B=(Lp)_1 L_0-(Lp)_0 L_1\), \(D_B=\det(LB,l)\), \(D_e=\det(Le,l)\), \(D_p=\det(q,l)\), and \(e=(1,i,0)\). The exact rescaled v-star determinant simplifies to
\[
\widehat V(t,n)=
-\frac{(z_n+z_p)D_B+(Bn)D_e+(B\cdot e)D_p}{b_tP_t^2}
-t(z_n+z_p)(Bn)D_p\left(\frac2{b_t^2P_t^3}+\frac1{b_t^3P_t^2}\right).
\]
This is the determinant of \(T\) from [the outer Taylor note](remaining_nonplanar_entry10_outer_taylor.md) with \(Ln\); all \(Ln\)-parallel terms are deleted. The radial density before angular averaging is
\[
 z_u z_p U(u;p)(z_n+t z_u)\,(t u_{\rm top}-n_{\rm top})\,
 \widehat V(t,n)(1-2Dt+t^2|u|^2)^{-1/2}\,dt .
\]
Taylor coefficients through degree 9 are evaluated exactly by sparse rational polynomial multiplication. For the moving \(n\), contract products of \(n\cdot p,n\cdot u,n\cdot e,n\cdot\bar e,n_{\rm top}\) using an exact recurrence: at degree \(m>0\) even, pair the first linear form with every other and divide the sum of dot products times the lower-degree moments by \(m+1\). This follows from Gaussian Wick divided by the radial moment in dimension 3; odd degree vanishes. For the remaining simultaneous orientation of \(u,p\), use the meridian and ordinary sphere even moments in the leading-coefficient note. No floating fitting is used for the Taylor coefficient functions.

For clarity, if \(a,b,P\) denote the u-star radii and perimeter and \(A_*,N_*\) the two rows in the leading note, we represent \(A_*\) with denominator \(a^2b^2P\) and \(N_*\) with denominator \(abP^2\). The additional \(1/(abP)^2\) in \(U=\det(N_*,A_*)/(abP)^2\) gives total denominator \(a^5b^5P^5\). After the normalized \(1/64\) angular constant and prolate Jacobian \((\xi^2-\eta^2)/8\), the denominator in the two-variable rational polynomial section is \((\xi^2-\eta^2)^4(\xi+1)^5\), with factor 2 absorbed into the numerator. Its degree-0 radial contribution reproduces the preceding independently derived rational density exactly. Reflection across \(\eta=0\) removes the odd terms only after generation. The aggregated degree-0 through degree-9 numerator has 128 terms, bidegrees 17 and 14.

## Certified two-dimensional cubature and radial error

Write \(\xi=2+2g,\ \eta=h/2\), \(0\le g,h\le1\). This parameterization has Jacobian 1; reflecting the positive half doubles the mass. The exact tensor Bernstein coefficients of the aggregate numerator on this unit square are strictly positive (their numerical range is about 0.1427 to 402.19). Positivity is asserted on the exact rationals in the replay, not inferred from samples. On each dyadic subbox, integrate the polynomial numerator exactly by its tensor antiderivative at the four corners; bracket the positive denominator by its monotonic corner values. Multiply the two exact rational quotient bounds by the proper reflected mass convention. Convert through Python Fraction to binary64, round outwards by one nextafter, and round accumulated endpoints outward at every addition. The \(128^2\) box prefix interval is \([5.087208127670082,5.439548510789428]\,10^{-6}\) on the replay. Simultaneous evaluation of the antiderivative columns and caching those rational values are the separable precomputations. A cold run took about nine seconds here (about six to generate the polynomial, then three for positivity and cubature through the indicated meshes).

To bound the omitted radial series, use the complex radius \(|t|\le1/4\). Here \(|u|\le9/4\), and \(a,b\ge3/4,\ P\ge3\). Each unweighted u-star component obeys \(|S_0|\le40\), because its scalar numerator is at most \(15+2(15)(1+(9/4)/3)=67.5\) and \(abP\ge27/16\). In the weighted component, the \(jS_0\) piece is at most 90, and the remaining numerator is at most \(2(15)(9/4)^2/3 + 5(5)(9/4)+8(3)(9/2)\); dividing by \(27/16\) gives \(|S_1|\le220\). Thus \(|U|\le17600\). The normal analytic factor has modulus at most \(25/7\) from \(1-|t||u|\ge7/16\), and \(|z_n+t z_u|\le25/16\). Together with \(|\widehat V|\le1800\) from [the uniform outer lemma](remaining_nonplanar_entry10_outer_taylor.md), this bounds the analytic radial density per orientation by \(10045|u||U|\). The \(u\)-volume bound \(2\pi\cdot 2\cdot 2=8\pi\) gives \(\int |u||U|\le316800\pi\). Hence the normalized integrated remainder beyond degree 9 is at most
\[
 \frac{316800(10045)}{128\cdot64}\,
 \frac{(1/16)^{10}}{11(1-1/16)}
 \le 3.425953\cdot 10^{-8}.
\]
This follows directly from Cauchy's coefficient estimate, the \(dt\) radial measure, and the domain's full \(v\)-sphere supplying \(4\pi\). Adding this tail to both outward prefix endpoints yields the stated interval.

The primary replay takes argument 9, and the sibling independently compares the exact prefix to the original perimeter-star density at \(t=1/64\) at three non-equivalent fixed u-shapes via product sphere quadrature with an explicit \(I/3\) covariance assertion. Absolute differences are below \(8\cdot10^{-18}\); this numerical comparison is not used in the certification. No other domains or master coefficients are enclosed by this packet.

[Certified interval replay](remaining_nonplanar_entry10_v_slice.py) and [independent original-perimeter cross-check](remaining_nonplanar_entry10_v_slice_direct_check.py), each with positional argument `9`.
