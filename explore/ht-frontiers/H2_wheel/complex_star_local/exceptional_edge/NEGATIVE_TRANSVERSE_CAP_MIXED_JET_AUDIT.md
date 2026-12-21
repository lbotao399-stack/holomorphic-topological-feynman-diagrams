# Adversarial audit of the small-detuning tested transverse endpoint

Audit target: the actual scaled cap with a fixed smooth profile \(\Psi(R,B)\) of \(R=(x+z)/\epsilon,\ B=y/\epsilon\), compact near \(R=0,B=1\), equal to one there, all physical \(t\), and the complete growing \(v\)-overlap. Apply the already defined symmetric transverse Hadamard finite part in \(u\), on the specific outer surface \(a=i+u,\ T=-\epsilon a(1+iu)\). This audit addresses the localized endpoint and not the full outer integral.

## Actual scaled stars and the potentially dangerous independent-parameter extension

A useful simplification is exact: \((i+u)(1+iu)=i(1+u^2)\), hence \(T=-i\epsilon(1+u^2)\). The angular phase on this transverse patch is *always* the negative-imaginary phase; the motion off the exceptional set comes from the simultaneous change of \(a\).

Write \(\alpha=(1-t)/2,\ \gamma=(1+t)/2,\ s_0=(1+\epsilon)^{-1}\), and \(Y=B-s_0\). The exact scaled stars have forms
\[
 \frac{U}{\epsilon^2 R}
   = b(a\alpha+\gamma)(s_0+Y)+R a\alpha\gamma ,
\]
\[
 \frac{V}{\epsilon}
   = c u+D_Y Y+R\ell+ RY q_1+R^2 q_2,
\]
where \(c=(1-iu)/(1+\epsilon)\), \(D_Y=-b(1+a)\), \(\ell=-(a+ab)\alpha-(a+b)\gamma+\epsilon s_0 b(a\alpha+\gamma)\), \(q_1=\epsilon b(a\alpha+\gamma)\), \(q_2=\epsilon a\alpha\gamma\). All coefficients are analytic on a fixed small parameter set including \(\epsilon=0\); \(D_Y=i\) at \(\epsilon=u=0\). The scaled bright factor is uniformly off its principal cut in the chosen small cap.

A subtle possible failure would be moving the dark constant to an *independent* parameter \(\sigma=u/[(1+\epsilon)R]\) after cancellation: a cancellation valid only on the original parameter graph would not suffice for the outer mixed-jet Taylor proof. Here the exact source inventory resolves it. **Every one of the 60 canceled nominal-order-two rows has \(p=0,q=2\)**. The shared dark quadratic factors out of their exact zero polynomial over \(\mathbb Q(a)\), whose precursor quotient is therefore itself zero. It remains zero with the dark star replaced by an independent symbol. Thus one may divide the source by the extra \(\epsilon\) before moving the dark pole, even in the independent-parameter continuation used to define the mixed jets. This is not merely pointwise cancellation on the two-surface.

## Uniform mixed jets: what was checked and what is not claimed

On the outer half of the transverse blowup put \(Y=Rv\), keeping \(\sigma\) independent in the normalized dark expression. Then \(V/(\epsilon R)=(1-iu)\sigma+D_Yv+\ell+R(vq_1+q_2)\). For bounded \(v\) the actual angular pole is uniformly normally transverse for small independent \(\sigma,u,R,\epsilon\); regular cut crossings at the angular face have nonzero \(v\) derivative. For large \(|v|\), with \(|Rv|\) in the cap support, this factor has size comparable to \(|v|\), its imaginary part stays off cut, and its \(u,\sigma,\epsilon\) derivatives cost no relative power of \(|v|\). Each \(R\) derivative costs at most one power from the bright factor or from the ordinary profile derivative \(B=s_0+Rv\); the same relative power counting holds for mixed derivatives. With \(d_b=i+k+p\ge5\) and radial row factor \(R^{d_b+q-6}\), the order-\(j\) angular-tail majorant through \(j=3\) is \(C|v|^{j+1/2-d_b}\). This is integrable and uniform in \(\epsilon\). The canceled numerator's divided difference changes only smooth coefficients after removing its shared dark square; it cannot destroy this bound.

On the inner half put \(\delta=|u|/(1+\epsilon)\), \(R=\delta\rho\), \(Y=\delta w\). For bounded \(\rho,w\), the actual scaled face crossing has limiting determinant \(t(1+\epsilon)/2\) at \(t=\pm1\), never zero; integrate the remaining physical \(t\) coordinate in the normal chart. For large \(|w|\), \(V/(\epsilon\delta)\) has size comparable to \(|w|\) and no cut wrapping. Two \(\delta\) derivatives cost at most two powers of \(|w|\), with \(u=\pm(1+\epsilon)\delta\); the joint integrable bound is \(C\rho^{d_b-9/2}|w|^{j+1/2-d_b}\), \(j\le2\). At small \(\rho\) and bounded \(w\) the dark real part stays near the nonzero side sign. The smooth scaled profile causes the already counted derivative costs via \(B=s_0+\delta w\); it does not introduce a moving hard boundary. These explicit estimates vindicate the compact-cap distribution convergence. They do not justify using the same seminorms at \(R\to\infty\), \(B\) far from one, or on the unsubtracted physical cube.

## Test sign and limits on cancellation

For the smooth even bump in the theorem, \(\chi(u)=1\) near zero. Symmetric integration by parts gives
\[
 \operatorname{FP}\int_{\mathbb R}\frac{\chi(u)}{u^2}\,du
 =2\int_0^\infty \frac{\chi'(u)}u\,du=-\frac83.
\]
Indeed \(\chi'(u)=-(4/3)u\,b(u)\) on \(u>0\) and the auxiliary bump \(b\) has integral one and centroid \(3/4\). The boundary term at zero is \(+2/\delta\), exactly the term subtracted. This independently fixes the negative sign; it is not a sign choice for the outer orientation. The known one-edge \(C/u^2\) and oriented weight then give the previously staged nonzero narrow-test coefficient. The one-sided simple poles change that narrow test only by \(O(1+|\log\eta|)\), and regular/log-density terms are smaller, so none can cancel its \(1/\eta\) contribution.

Changing between two fixed smooth scaled cap profiles that agree in a neighborhood of \(R=0,B=1\) cannot change this \(\eta^{-1}\) coefficient. Their difference is supported away from the joint edge and has no inverse-square term: in that bounded region the separated canonical star charts persist, including the ordinary transverse face pieces. The exactly reflected cap with the same profile instead doubles the coefficient. This inspection does not exclude cancellation with profiles extending out of the bounded first-scale region, \(\epsilon\)-dependent shrinking profiles, or the full outer integrand with its stronger terms. The theorem thus detects a specific local tested \(\epsilon^{-3/2}\) contribution after the selected transverse renormalization, not a general obstruction for every decomposition or contour.

The companion replay checks the exact parameter simplification, scaled star polynomials, the common \(V^2\) factor in all canceled rows and the bump sign, using the existing compact Rows cache. It does not purport to machine-check the distribution estimates.