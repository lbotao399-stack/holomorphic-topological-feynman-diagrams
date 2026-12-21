# Minimax-optimal subthreshold top-hat moment design

Use the original-tent setup and smooth signed annulus model from ORIGINAL_TENTS_FINITE_SCAN_OBSTRUCTION_AND_MOMENT.md. All chosen centered top-hat dimensionless widths are constrained to 0≤s≤S=a/2, so the exact response is B(s)=s M1/2−3s² M2/4+s³ M3/3. Individual readings have deterministic absolute error ≤δ, with no prior bound on the signed input. The smallest achievable worst-case error for M1 is exactly
   (2/S)(6+3√3)δ = (24+12√3)δ/a.
The three-probe rule below achieves this; neither additional subthreshold probes nor a deterministic adaptive or nonlinear estimator improves it.

Write x=s/S and q(x)=B(Sx), so q is cubic and q(0)=0 is known without measurement. Use the three widths s_i=S x_i where
   x₁=(√3−1)/(2+√3),   x₂=(√3+1)/(2+√3),   x₃=1.
For i=1,2,3 define the exact derivative weights
   λ_i=(∏_{j≠i} x_j)/(x_i ∏_{j≠i}(x_i−x_j)),
where the products use just the three nonzero nodes. Interpolation including the known origin gives q′(0)=∑ λ_i q(x_i), and the estimator is (2/S)∑ λ_i B_obs(s_i). The signs of λ are +,−,+ since the nodes are increasing. To calculate the sum of absolute values take the exact cubic
   q_*(x)=T₃(−√3/2+(1+√3/2)x),   T₃(z)=4z³−3z.
It vanishes at x=0, stays within [−1,1] on [0,1], and satisfies q_*(x₁)=1, q_*(x₂)=−1, q_*(x₃)=1 (the images are −1/2,+1/2,1). Hence ∑|λ_i|=q_*′(0)=6+3√3. Each of the three independent bounded errors can have the sign of its weight, so this upper bound is the exact worst-case error for the rule. No general Markov inequality is assumed; the value follows from this interpolation witness.

For a linear exact design using arbitrary many subthreshold widths, its derivative weights must reproduce q_*′(0), so their absolute sum is at least q_*′(0) by |q_*|≤1. More generally, both q=±δ q_* are actual data curves in the signed annulus model: the moment map f↦(M1,M2,M3) is surjective already among f(w)=χ(w)∑_{j=1}³c_jw^−j, for a nonzero nonnegative smooth bump χ supported in the annulus. Its Gram matrix is positive definite because the three inverse monomials are linearly independent on the interval where χ is positive. The three polynomial coefficients therefore can be set arbitrarily. On either curve an adversary can report zero at every width, including adaptively chosen widths, since the actual value lies in [−δ,δ]. The two indistinguishable M1 are ±(2/S)δ q_*′(0), so any deterministic estimator must err by at least that amount on one input. This remains true if the whole subthreshold response is provided with a uniform error bound. With additional bounded input-class priors the exact scale may change if they exclude these witnesses; no assertion is made for labels, positivity constraints, Gaussian probes, or widths beyond S.