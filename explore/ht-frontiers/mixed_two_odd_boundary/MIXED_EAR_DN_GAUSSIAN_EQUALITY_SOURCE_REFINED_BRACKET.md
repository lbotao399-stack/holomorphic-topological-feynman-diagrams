# Refined actual Gaussian equality source bracket

For the same fixed physical Gaussian \(H(p)=e^{-p^2}\), at exactly observation \(w=1\), the unique simple reflected equality-source magnitude satisfies
\[
129/200=.645<b_{G,\rm eq}<.925=37/40.
\]
The same magnitude applies to the positive physical source by the exact equality reflection polynomial. Uniqueness and source simplicity are from the strict quotient comparison over \(0<b<2\) in MIXED_EAR_DN_GAUSSIAN_EQUALITY_SOURCE_AND_FIRST_BOUNDED_BIFURCATION.md; the present note adds only the two tighter endpoint signs. These are actual fixed-width Gaussian values, not the near-origin threshold-zero source or the universal far source.

Run `node MIXED_EAR_DN_GAUSSIAN_EQUALITY_SOURCE_REFINED_BRACKET_REPLAY.js`. It evaluates the two endpoint sources in a single run, sharing all correlated old shape bins; it passed with complete normalized lower \(0.0054575099832\) at .645 and complete upper \(-0.0024136735993\) at .925, in \(\mathcal A=(96\sqrt\pi/5)xF\) units. The compact method is the same directed equality ear and covariance-pin bracketing in MIXED_EAR_DN_GAUSSIAN_BOUNDED_ROOT_SIGNS.md, with 480 compact shape bins, 144 exact positive pin bins, and 192 angular bins. The comparison uses only \(w=1\); the older finite observation sign modes are not rerun.

The improvement over simply dropping or crudely bounding the entire shape tail is a short, exact power envelope in bins from 14 to 1600. For the native shape coordinate \(s\), the two endpoint Beta densities give an active folded lower of \((4/(5\sqrt{\pi}))s^{-3/2}(1-15/(16s))\), and upper \((4/(5\sqrt{\pi}))s^{-3/2}+(3/(16\sqrt{\pi}))s^{-7/2}\). These follow by the same Beta endpoint tangent and positive half bounds in the bounded sign proof. The mixed fair Laplace bound is \(.56s^{-2}+1.17s^{-5/2}\); the actual phase-pin product can only lower the active by that full amount or raise it by at most half that amount, since \(-1/2\le\Phi\le1\). Thus integrate on each bin the lower positive-part envelope
\[
.451s^{-3/2}-.425s^{-5/2}-.56s^{-2}-1.17s^{-5/2}
\]
(take the maximum of its integral and 0), and the upper \(.452s^{-3/2}+.107s^{-7/2}+.28s^{-2}+.585s^{-5/2}\). The endpoint inequalities on the rational decimal coefficients follow directly from \(\pi\) bounds. Multiply the resulting positive shape-mass intervals by the genuine integrated ear's signed bin bounds; decreasing observation-equality ear \(U_1(s)\) gives the bounds from its two endpoints. Beyond 1600 the same upper power envelope integrates explicitly; the lower ear is bounded by \(-P^\flat(\infty)\), and its upper by \(U_1(1600)\). No tail signs are inferred from compact quadrature. This bracket does not give any statement about the order or number of earlier finite-width contacts.
