# A physical cubic boundary layer and negative cubic at a near-origin/remote double tuning

For the original compensated equal-chord DN labels, choose one fixed nonnegative smooth even bump \(\psi\) supported on \([-1,1]\), with positive-ray mass one and \(\psi(0)>0\). Let the near-origin derivative be \(H_\epsilon(p)=\epsilon^{-1}\psi(p/\epsilon)\) and \(h_\epsilon\) its bounded anchored odd primitive. At each fixed \(\epsilon>0\) and fixed physical source \(0<a<2\), the actual directional cubic coefficient in \(xF(w)\) satisfies, as \(\epsilon\downarrow0\),
\[
\boxed{\ \mathscr R_\epsilon(a)=
-\frac{(1-a/2)^4\,\psi(0)}{240\epsilon}
+O(1+|\log\epsilon|)\ } .
\]
The error is uniform on compact source intervals below 2 (with fixed bump shape). This is a genuine physical coefficient of each smooth marker, not the cubic Taylor coefficient of a literal zero-threshold atom. The singular \(\epsilon^{-1}\) term quantifies why those two operations cannot be identified.

Mix this marker with a fixed-shape translated remote primitive \(h_{B,P}\) at distance \(P\) from [the remote marker theorem](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_TUNER_AND_PURE_EQUALITY_CUSP.md), with a positive weight. For all sufficiently small finite \(\epsilon\) and independently sufficiently large finite \(P\), there is exactly one physical source and positive weight for this fixed pair that cancel both the directional linear and quadratic coefficients. Its source is in \((7/5,29/20)\), and its actual full cubic is strictly negative. Once chosen the amplitude is evaluated with this one fixed source, fixed weight, and fixed marker as \(w\) varies; no retuning along \(w\). No sign of the full equality value or number of finite observation-ratio zeros is claimed.

## Deriving the singular dimensionless coefficient

For a fixed smooth marker the original linear-shape term followed by the fair-ear quadratic is legitimate under the native radial integral. Use the notation and exact \(E_2\) formula of [the physical cubic master](MIXED_EAR_DN_DOUBLE_TUNED_NEGATIVE_CUBIC.md). Only one term in \(E_2\) has two mean derivatives on the **derivative insertion**:
\[
(\theta^2/2)F_\theta^4\,\bar H_\epsilon''(m),\qquad m=1-\theta.
\]
The original \(8/189\) prefactor, the pin coefficient \(k\sqrt b\), and the native radial tilt combine into the normalized coefficient \(1/40\) with \(T\sim\mathrm{Exp}(1)\), \(R\sim\mathrm{Beta}(1/2,11/2)\) and \(m\) uniform, explicitly \((8/189)(1024/(525\sqrt\pi))(1/\sqrt\pi)B(1/2,11/2)/B(1/2,5)=1/40\), exactly as in [the passive cusp master](MIXED_EAR_DN_PROJECTIVE_CUSP_WEIGHTED_BRIDGE.md). Thus this term is \(1/40\) times the \(H_\epsilon''\)-pairing with the weighted bridge density for \(Z=m+\sqrt{d/(RT)}Y\), \(d=m(1-m)\), at angular weight \(W_a(m)=\theta^2F_\theta^4/2\).

Split \(W_a(m)=W_a(0)+O(m)\), uniformly in the source interval, with \(W_a(0)=(1-a/2)^4/2\). By [the exact unweighted bridge rational law](MIXED_EAR_DN_CUSP_RATIONAL_LAW_AND_COMPACT_CURVATURE.md), its density is flat on \([0,1]\), and the left density derivative at zero is \(1/3\). Hence the distributional second derivative has a negative delta \(-\delta_0/3\) and a locally bounded regular part near zero. (There is also an isolated feature at \(z=1\), outside this support.) Pairing the constant angular piece with \(H_\epsilon''\) gives exactly the delta contribution
\[
\frac1{40}\frac{(1-a/2)^4}{2}\left(-\frac13\right)H_\epsilon(0).
\]
The remaining \(O(m)\)-weighted bridge density has bounded continuous second derivative near zero. Indeed the Student \(f_0\) second derivative is bounded by \(9/\sigma^3\) with \(\sigma^2=d/R\); multiplication by \(m\) makes the small-\(m\) part integrable. On \(m\ge1/2,\ |p|\le1/4\), its absolute argument stays at least \(1/4\), and the scale-free second derivative bound \(9/|s|^3\) applies. These bounds are uniform before the \(R\)-average, so the residual pairing is \(O(1)\) because \(H_\epsilon\) has fixed \(L^1\) mass.

Every other cubic contribution needs either only the primitive/derivative value or a single mean derivative of the derivative insertion. Values give \(O(1)\): the primitive is bounded, and the derivative convolution is bounded by a constant times \(\sqrt{L/d}\) times its fixed mass. For a first mean derivative use the minimum of \(\|H_\epsilon'\|_\infty=O(\epsilon^{-2})\) and \(C L/d\) via the bound on the differentiated Gaussian kernel, with \(L=tR\). Split the angular endpoints at distance \(\epsilon^2\) from 0 or 1: the first bound costs a constant there, the second costs \(O(L(1+|\log\epsilon|))\) elsewhere. All native radial powers required in the cubic then integrate with \(e^{-t}\) and only bounded polynomial factors of \(t\), uniformly on the source interval. This proves the claimed exact leading coefficient and controlled error. At no point is a second derivative taken under a literal atom shell.

## Actual finite double tuning and the remote contribution

The near-origin linear/quadratic coefficients converge coefficientwise, uniformly with source derivatives on \(0\le a\le2\), to the exact shell-zero coefficient kernels \(C_0(a),Q_0(a)\) verified in [the near-origin sign theorem](MIXED_EAR_DN_NEAR_ORIGIN_ACTUAL_QUADRATIC_NEGATIVE.md). This statement uses the smooth-profile expansion followed by absolutely convergent shell superposition; it is **not** a statement about a singular marker Taylor series. For the remote profile, \(P^2(C_B,Q_B,\mathscr R_B)\) converge uniformly on the same source interval by the direct native coefficient rescaling proved in [the mixed-marker physical cubic theorem](MIXED_EAR_DN_DOUBLE_TUNED_NEGATIVE_CUBIC.md).

The determinant for the two lower coefficients \(Q_\epsilon P^2C_B-C_\epsilon P^2Q_B\) therefore tends coefficientwise to the exact polynomial
\[
\frac{3465a^8+406344a^7+1900296a^6+9919648a^5+4575888a^4+35709440a^3-46258432a^2-14610432a-80230400}{3051985305600}.
\]
See `node MIXED_EAR_DN_NEAR_ORIGIN_CUBIC_LAYER_REPLAY.js` for the exact rational check: it verifies the full near-origin Q polynomial, evaluates the determinant identity at nine rational sources (degree at most eight), and checks exact signs at \(7/5,29/20\). Descartes gives one positive root counted with multiplicity, hence simple. The strict signs outside a short neighborhood of this root and the nonzero derivative within that neighborhood transfer to the finite-marker determinant because its polynomial coefficients converge. The transfer is uniform for all \(0<\epsilon\le\epsilon_0\) and \(P\ge P_0\), with independently chosen cutoffs. This excludes any simultaneous zero elsewhere in \(0\le a\le2\). A nonnegative physical source has positive linear cusp for these nonnegative derivative profiles, so it contributes no additional simultaneous tuning.

Within the bracket \(C_\epsilon<0\) for sufficiently small \(\epsilon\) by the exact near-origin source polynomial, and \(P^2C_B>c>0\) for sufficiently large \(P\) by the strict leading passive tail \(\lambda(a)/40\). Thus the required unique mixing weight \(\ell=-C_\epsilon/C_B\) is positive and at most \(C P^2\). At the tuned source, \(|P^2\mathscr R_B|\le C'\) from the same uniform native remote coefficient limit, so the complete remote cubic contribution \(|\ell\mathscr R_B|\) is bounded by \(CC'\), independently of \(\epsilon,P\). The near-origin singular coefficient is strictly negative with size \(c_\psi/\epsilon\) throughout this fixed source bracket, and it dominates both its logarithmic error and the bounded remote contribution when \(\epsilon\) is sufficiently small. This proves the negative full **physical** cubic at fixed \(\epsilon,P,a,\ell\), with the lower terms exactly zero. No literal atom Taylor argument, order exchange in \(w\), or signed marker subtraction is used.
