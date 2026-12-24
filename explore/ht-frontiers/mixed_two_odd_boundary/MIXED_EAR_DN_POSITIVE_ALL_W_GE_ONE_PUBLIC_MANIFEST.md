# Release manifest: physical DN positivity for all \(w\ge1\) at \(B/x=1\)

Scope throughout: the same two actual original ungated compensated equal-chord DN labels, common physical orientation, original bounded tanh marker at \(\Delta=B/x=1\). The independently cold-verified exact tuner lies in \(a=-\gamma\in[.57,.62]\). The late finite-ratio proofs are uniform on that source bracket.

## Main late packet and cutoffs

* MIXED_EAR_DN_POSITIVE_FINITE_RATIO_ONE_TO_107.md is the result; MIXED_EAR_DN_POSITIVE_FINITE_RATIO_ONE_TO_107_REPLAY.js is its standalone Node replay (no filesystem inputs, only built-in worker threads).
* Six closed \(w\)-panels \([1,1.002]\), \([1.002,1.005]\), \([1.005,1.01]\), \([1.01,1.02]\), \([1.02,1.04]\), \([1.04,1.07]\). Raw directed lower values .01764070872, .01854701437, .01870614163, .01851172487, .01835005112, .02146702283; the guard requires each \(>.017\). The physical margin is \(xF_{\rm DN}(w)>49/10^5\).
* Compact shape \(b\in[.02,8]\), 558 b-panels. Ear q-node table \(q\in[q_9,4]\), \(q_i=4(i/512)^2\), \(q_9=81/65536\), 503 midpoint panels; all \(q<q_9\), \(q>4\) ear pieces are analytically bounded. Gaussian marker integration uses 320 split boxes and 96 directed Gauss subintervals for the paired Gaussian kernel with explicit small tails. The nonnegative old pin marginal controls the full b-corner \(0<b<.02\).
* Active \(b\in[8,64]\): 560 contiguous b-panels with the true signed radial ear test. Active beyond 64: complete analytic one-sided Beta endpoint bound. Mixed shells: \([8,16],[16,32],[32,\infty)\), respectively using \(S(8)<.019,S(16)<.0083,S(32)<.0077\) (conservative full-tail bounds on the finite shells also). These cover the whole physical domain; no empirical tail or fixed-width extrapolation.

## Exact dependencies

1. Published equality-scale source inputs: MIXED_EAR_DN_FINITE_TANH_GLOBAL_CUSP_TUNER_UNIQUENESS.md and MIXED_EAR_DN_EQUAL_RATIO_TOTAL_POSITIVE_CUSP_BRACKET_REPLAY.js. The late density proof does **not** use the equality density sign.
2. General exact physical transfer: MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md. The equality-only normalized version is MIXED_EAR_DN_EQUAL_RATIO_SEPARATED_TWO_VARIABLE_KERNEL.md (helpful for comparison, not required to execute).
3. Analytic near-equality and error formulas: MIXED_EAR_DN_NEAR_EQUALITY_EAR_COMPARISON.md and MIXED_EAR_DN_FINITE_RATIO_MIDPOINT_ERROR_IDENTITIES.md. These contain the paired source factor and Gaussian score bounds used in the compact interval.
4. Exact shape: MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md and scalar endpoint implementation MIXED_EAR_DN_ERFCX_SCALAR_DIRECTED_TRANSFER.md. Their earlier mathematical context is MIXED_EAR_DN_TUNED_QUADRATIC_EXACT_BETA.md and MIXED_EAR_DN_MIXED_PIN_EXACT_NATIVE_SCALE_LAW.md. The main replay internally checks the finite Bernstein signs, moments and erfcx tail, so no executable is imported.
5. Exact mixed-shell guard: MIXED_EAR_DN_POSITIVE_FINITE_RATIO_107_TO_115_MIXED_TAIL_REPLAY.js. Run independently: it certifies all three rational S-thresholds from native exact moments. The late density replay embeds those thresholds and performs no stochastic old-shape step.
6. For proof context of the compact Taylor/Gauss arithmetic use MIXED_EAR_DN_POSITIVE_FINITE_RATIO_115_TO_TWO.md or MIXED_EAR_DN_POSITIVE_FINITE_RATIO_FIVE_QUARTERS.md. Their sign theorems are not used as inputs to the six-panel near-equality enclosure.

## Contiguous coverage

* \([1,1.07]\): this late packet.
* \([1.07,1.15]\): MIXED_EAR_DN_POSITIVE_FINITE_RATIO_107_TO_115.md + _REPLAY.js and the independent _MIXED_TAIL_REPLAY.js above.
* \([1.15,2]\): MIXED_EAR_DN_POSITIVE_FINITE_RATIO_115_TO_TWO.md + _REPLAY.js. All seven panels cold EXIT0.
* \([2,\infty)\): published MIXED_EAR_DN_TUNED_RATIO_TWO.md and checked prerequisites.

Consequently the actual finite normalized density is positive at every \(w\ge1\); no positive-ratio zero can occur at or above equality. Combine separately with the published strict negative window \(0<w\le1/2600\) and analyticity away from equality to localize all positive zeros to \((1/2600,1)\), with at least one genuine sign-changing root and no uniqueness inference. All filenames here are exact staged basenames under the common boundary packet directory. The public repository-relative folder can be chosen without changing replay imports (there are none).
