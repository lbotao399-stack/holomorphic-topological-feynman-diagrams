# Quantitative narrow-terminal error on the named rank-five amplitude

For the fully named physical graph and profiles of SIMPLE_RANK5_NAMED_LABEL_NARROW_TERMINAL.md, the old conditional response actually obeys
$$
 R O(R)=C+O(R^{-1/17}),\qquad R\to\infty,
$$
where C>10^(-14) by the compact-box lower bound. In particular for f0=tent_δ, g=tent_A at fixed 0<δ/A<1,
$$
 K(L)=\epsilon\frac{L}{2A}\left[-C\log(A/L)+O_{\delta/A}(1)\right].
$$
Thus the previously proved (o(L\log(A/L))) is improved to (O(L/A)) in the complete physical amplitude. The constants are controlled by finite-dimensional chart derivative envelopes and Gaussian moments, as described below. No practical numerical Gaussian-width threshold is asserted.

## Quantitative ratio-tail displacement

After the sourced ear has been integrated, each old core term is a signed homogeneous six-edge projective K4 chart times the independent positive p³e^(−p)/6 law and a bounded multiplier \(\operatorname{sgn}(X_0) W_p(X)\), whose ear factors are f_λ(q) with λ=p/G. Our determinant provides a smooth-in-r, polynomial-Gaussian envelope in real pivot variables y on the closed ratio cube (the same one as the log-free coarea theorem). In an exceptional unbalanced-triangle chart its value has an additional r3 factor. This controls the total variation of T times the set \(U=|X_0/X_1|>T\) by a chartwise constant uniform in r and p; it also controls its limiting single-ray coarea. Therefore discarding any r_j<ε makes an O(ε) change in T times the tail and in the candidate limit. So does discarding p<ε or p>1/ε, since the p distribution has finite mean and probability O(ε) on these sets. These estimates hold for all channels individually even though the final sum has signs.

On the retained region fix the projective gauge t_min=1. Conductances are at most one, hence G≤3 and λ=p/G≥ε/3. The physical coordinate matrix \(X=G_B^{-1}\operatorname{diag}(\sqrt{t_B})y\) has norm O(ε^(-5)), because there are five ratio scales. The row of X_1 has Euclidean norm ℓ≥c>0 uniformly (nonzero entries in a fixed signed real pivot inverse have a common lower bound, and \(\sqrt{t_B}\ge1\)). Since |f_λ′|≤λ^(-1/2), the y-Lipschitz coefficient of each W_p is O(ε^(-11/2)). The signed determinant's own y-derivative is uniformly polynomial times Gaussian, without ε loss.

Use normalized real coordinates z=X_1/ℓ and tangential Y perpendicular to its row. Then X_0=A_0(Y)+b z with |b|/ℓ=O(ε^(-5)), \(N=|A_0(Y)|/\ell=O(\epsilon^{-5}\|Y\|)\). On either side set z=±u/T. If T>2|b|/ℓ, the event U>T is exactly
$$
 0<u<\frac{N}{1\mp\operatorname{sgn}(A_0)b/(T\ell)} .
$$
On that interval the sign of X_0 agrees with sign(A_0); it cannot cross zero, as follows immediately from the inequality |A_0±b u/T|>ℓu and the bound on b/T. At A_0=0 the event is empty. Thus the discontinuous sign multiplier costs **no** continuity estimate along this exact coarea chart. The interval-length difference from (0,N) has magnitude O(T^(-1) ε^(-10)||Y||). The change in the remaining integrand along z is bounded by its y-derivative and W's Lipschitz estimate times u/T. Integrating u up to 2N costs O(T^(-1) ε^(-16)) against an integrable polynomial times exp(−||Y||²); factors from z can also be absorbed since u/T≤O(||Y||) when the retained-region condition holds. This proves, after the finite chart sum and gamma integration,
$$
 T\mu(U>T)=T_\infty+O\big(\epsilon+T^{-1}\epsilon^{-16}\big).
$$
Set ε=T^(-1/17). The threshold inequality on b/T holds for all sufficiently large T, since 5/17<1. Compact T can be covered by enlarging the fixed error constant using the absolute log-free tail bound. This is a quantitative estimate about the actual weighted signed measure, not a synthetic test profile.

## Layer cake and the complete outer width integration

The earlier exact relation
$$
 R\int e^{-(R/U)^2}d\mu
 =\int_0^\infty 2v e^{-v^2}\,R\mu(U>R/v)dv
$$
transfers the O(T^(-1/17)) estimate to O(R^(-1/17)); integration uses the finite moment ∫2 v^(2+1/17)e^(−v²)dv. For T<1 in its auxiliary tail the uniform log-free envelope gives the same bound after increasing the constant, or the exponentially small v≥R range can be separated. Once the finite signed source and character sums are restored this gives R O(R)=C+O(R^(-1/17)).

At tents define η=L/A, ρ=δ/A, and w(s)=−(1−s/ρ)(1−s) on (0,ρ), so w(0)=−1. The old singleton pair formula re-scales to
$$
 K(L)=\frac{\epsilon\eta}{2}\int_0^{\rho/\eta} w(\eta t) O(t)dt .
$$
Split at t=1, use bounded O on (0,1), and for t≥1 use \(O(t)=C/t+O(t^{-1-1/17})\). The latter remainder is integrable on (1,∞). The Lipschitz difference w(ηt)−w(0) divided by t integrates to a bounded constant because its absolute value is ≤const_ρ ηt. Hence the whole bracket is −C log(1/η)+O_ρ(1). If M is any explicit upper bound on that constant, the sign holds whenever log(A/L)>M/10^(-14). The proof identifies all quantities needed to bound M: a chart count, a lower pivot row norm, ratio-polynomial determinant and Gaussian derivative envelopes, and elementary Gaussian/gamma moments. No such (likely extremely conservative) calibrated (\eta) is reported as a practical threshold.

Replay check_simple_rank5_narrow_coarea_quantitative.py verifies the exact displaced interval and same-sign rule at representative rational inputs, the tail balancing exponents, and the final elementary tent logarithm. The global estimates, not these finite tests, establish the coarea rate.

### Explicit finite subleading term

The absolute integral (B_O=\int_0^1O(t)dt+\int_1^\infty[O(t)-C/t]dt) exists by the rate just proved. With the conventions above the exact asymptotic refinement is
$$
 K(L)=\frac{\epsilon\eta}{2}\left[
  -C\log(1/\eta)+C(1+\rho/2-\log\rho)-B_O+O_\rho(\eta^{1/17})
 \right].
$$
Indeed ∫_η^ρ w(s)ds/s=−log(1/η)+1+ρ/2−logρ+O_ρ(η). For the integrable remainder, replacing w(ηt) by w(0)=−1 and extending the finite interval produces O_ρ(η^(1/17)) by Lipschitz control against t^(-1-1/17) and its tail. This characterizes the finite term without claiming an elementary value of B_O.