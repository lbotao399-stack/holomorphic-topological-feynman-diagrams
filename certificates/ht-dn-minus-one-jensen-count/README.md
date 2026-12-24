# Two-anchor holomorphic bound on the fixed-source real observation roots

In the established physical Gaussian response at a=−1, the actual real roots in the present open existence bracket \((.90054,.99987)\) have odd total vanishing multiplicity and multiplicity sum less than 5100. This deliberately coarse analytic number is not uniqueness and not an experimentally useful root count; its point is a rigorously bounded real root family for this fixed source, without any new endpoint or large width computations. It relies on the physical value, not the sign of the normalized finite-part J. 
## Exact coordinate avoiding the complex attenuation obstruction

Let \(\delta=1-w\) and choose the *actual* passive damping coordinate \(z=\alpha=\delta^2/w\), not simply δ². On the right half-disk \(D=\{\Re z>0,\ |z|<R=1/40\}\), use the inverse branch
\[
\delta=\sqrt z\,\sqrt{1+z/4}-z/2,\qquad w=1-\delta .
\]
This is holomorphic, agrees with the physical positive δ at \(\alpha(.9)=1/90\), and satisfies \(|\delta|<.2\) by the elementary triangle bound. It has \(\Re\delta>0\): otherwise continuity in the connected half-disk from the positive real anchor would pass through \(\delta=iv\), where \(\Re(\delta^2/(1-\delta))=-v^2/(1+v^2)\le0\), impossible. For δ=u+iv,
\[
\Re(\delta^2)=|1-\delta|^2\Re z+u|\delta|^2>u|\delta|^2,
\]
so \(u>|\delta|/\sqrt2\) and, crucially, \(\Re(\delta^2)>|\delta|^3/\sqrt2\). Both original passive and ear radial damping therefore have strictly positive real part on this exact complex domain. No unjustified extension across the cusp or to an entire w-disk is used.

## Uniform complex bound on the actual divided normalization

Continue the exact separated \(f=w^{-1}e^{-zb}\mathcal B_w(b)U_w(b/w)\) with the original Gaussian means and phases. Since \(\Re w>.8,|w|<1.2\), the mixed pin factor obeys \(|(1-2wbu)e^{-wbu}|\le1+3/e<3\). Thus \(\int|\mathcal B_w|db\le\int A+3\int M_{\rm bare}\le6/5+3(7/5)=5.4\). The active mass is its exact beta value 6/5 (see MIXED_EAR_DN_GAUSSIAN_J_ABSOLUTE_RESIDUAL.md). For the unpinned mixed fair mass, \(\tfrac12 E r_+^{-1}=.4\) from \(E_{\rm native}U^{-1}=2\) and \(E Y^{-1}=8/5\) in the exact inverse-conductance tilt of MIXED_EAR_DN_OLD_SHAPE_UNITY_TILT_FACTORIZATION.md; \(\tfrac12 E r_-^{-1}\le1\) from \(r_-=4(1-YU)\ge4(1-Y)\) and \(E(1-Y)^{-1}=8\). Also \(|\mathcal B_w|\le4\) for \(b\le1\), \(|\mathcal B_w|\le6 b^{-3/2}\) for \(b\ge1\) by the actual real-rate endpoint bounds applied to this absolute complex multiplier: active (le .452b^{-3/2}+.11b^{-7/2}) and mixed bare (le .56b^{-2}+1.17b^{-5/2}), in MIXED_EAR_DN_GAUSSIAN_BOUNDED_OBSERVATION_DERIVATIVE_REDUCTION.md and MIXED_EAR_DN_GAUSSIAN_J_ONE_TO_FOUR_EXACT_BUDGET.md. For b≤1 each unpinned ray average has unit probability, so A+3Mbare≤4. For b≥1 their total with mixed multiplier ≤3 gives ((.452+.11+3(.56+1.17)) b^{-3/2}<6b^{-3/2}).

For both complex means \(\mu_\pm=1-\theta\pm w\theta\), \(|\mu_\pm|\le1.2\), \(|\Im\mu_\pm|\le.2\). Continue h by its entire Gaussian primitive along a straight segment: \(|h(r_L\mu_\pm)|\le1.3\) for \(0\le r_L\le1\), while \(|e^{-r_L^2\mu_\pm^2}|\le1.05\). Keep the physical rational kernels and bound \(|1+wL/b|\ge1+.8L/b\). The D ear is then <2.2, using \(\int|K_D|dL\le.375\) and \(\int F^4/\sqrt d=227\pi/128\). The true minus ear costs <3.6 by its coefficient ≤2.2, \(\int F^3=5/4\), primitive cap 1.3, and \(e^{-4\Re w L}\). For the plus ear retain its actual explicit factor |\delta|: it has both bounds \(1.95|\delta|\sqrt b\) from the rational K_P moment, and \(3.5|\delta|^{-1/2}\) from the ear damping and \(\Re(\delta^2)>|\delta|^3/\sqrt2\). Split its B-weighted integral at \(1,|\delta|^{-3}\). The three expenses are respectively ≤\(5.2|\delta|\), \(35.1|\delta|\log(1/|\delta|)\), and \(42|\delta|\), totaling <23. Together with the nonplus costs and \(|1/w|<1.25\), this yields \(|\mathcal A(w(z))|<100\) on D. On each compact subset both decays have positive real rates, making the integral holomorphic by uniform positive absolute domination; the boundary estimates above are for the supremum, not an interchange at the boundary.

## Two anchors and the effective bound

The conformal coordinate \(\psi(z)=z/[1-(z/R)^2]\) maps D onto the right half-plane. Its real part is \(\Re z (1-|z/R|^2)/|1-(z/R)^2|^2>0\); injectivity follows since equality gives \((z_1-z_2)(1+z_1z_2/R^2)=0\). The boundary diameter and semicircle map respectively to the middle and outer imaginary rays and poles at ±R, proving properness and surjectivity (or take the corresponding quadratic inverse).

Use actual physical anchors w0=.9 and w1=.99987. The independently verified values are \(\mathcal A(w_0)>.037\) and \(\mathcal A(w_1)<-.00019\): the latter is the signed equality upper −.0033968969 plus the cold collar variation upper .003203764041. Write \(t_i=\psi(\alpha(w_i))\). Then \(t_0<.014\) by \(\alpha(w_0)=1/90\) and \(R=1/40\); \(t_1>1.69\cdot10^{-8}\) by \(s_1=.00013\). All physical real zeros in the stated bracket map to t∈(t1,t0), and multiplicity is preserved by the analytic maps.

At each anchor take the disk coordinate \(\zeta\mapsto(\zeta-t_i)/(\zeta+t_i)\) on the half-plane and apply Jensen's formula with the common bounded holomorphic supremum 100. The sum over zeros of each logarithmic weight is bounded by log(100/.037)<8 or log(100/.00019)<14 respectively, taking disk radii to one. For any real t in the interval, the combined weights are
\[
\log\frac{t_0+t}{t_0-t}+\log\frac{t+t_1}{t-t_1}
\ge2t/t_0+2t_1/t\ge4\sqrt{t_1/t_0}>.00436 .
\]
Hence total real vanishing multiplicity is \(<22/.00436<5100\). The real value has opposite signs at the verified bracket endpoints, so the finite multiplicity sum is odd. This yields no sharp number; complex geometry degenerates at equality, and Jensen cannot establish uniqueness or monotonicity within the bracket. All old endpoint replays are intentionally reused, not repeated.

Optional scalar replay: the adjacent MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_TWO_ANCHOR_JENSEN_ROOT_COUNT_REPLAY.js is an exact rational check of the conservative complex modulus, endpoint logarithms and combined Jensen weight. Run the script with Node.js; the exact arithmetic replay prints `two-anchor numerical guards PASS`.