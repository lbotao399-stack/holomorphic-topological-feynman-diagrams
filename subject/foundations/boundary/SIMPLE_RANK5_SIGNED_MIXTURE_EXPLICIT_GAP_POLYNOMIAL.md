# An explicit polynomial minimum-gap bound for signed finite-mixture projective recovery

Scope: fixed k≥2, compact annulus [a,b] with a>0, fixed absolute weight floor w_*>0, TV-normalized ordered signed k-atom profiles with first weight positive and minimum spatial gap ≥Δ, and continuum ratio data on a fixed positive compact width interval I of nonzero length. No assumption on total signed mass, anchor stratum, or absence of real poles. Set δ=min(1,Δ) (fixed coordinate units). If h is Euclidean parameter distance and d_P is the sup of projective sine distance of the two amplitude pairs over jointly defined points of I, then
  d_P ≥ c δ^K h,
with a concrete coarse exponent described below. Constants are fixed by k,a,b,w_*,I and the Gaussian kernel, not by Δ. This is an explicit polynomial power, not a sharp collision exponent or a finite-sampling assertion.

## A polynomial projective bound from the first 2k ordinary moments

Write y=x², so consecutive y nodes have gap at least 2aδ and lie in [a²,b²]. For every real κ put E=max_(1≤r≤2k)|M_r(ν−κμ)|, and define P=max(2k−1,3k−3). Then E≥c δ^P h, uniformly in κ.

To prove this, test each ν node y_i^ν with the polynomial y ∏_j(y−y_j^μ)∏_(j≠i)(y−y_j^ν), of degree 2k and zero constant term. Its coefficient sum is uniformly bounded, and its ν evaluation is only the ith term with magnitude ≥ c δ^(k−1)∏_j|y_i^ν−y_j^μ|, by the nonzero weight floor. If any nearest μ node is farther than (2aδ)/3, this gives E≥cδ^(2k−1), sufficient since h is bounded. Otherwise nearest-node pairing is one-to-one (two ordered ν nodes cannot fit inside the same small μ neighborhood), and thus matches the orders. Other μ distances are bounded below by cδ, so each paired node distance is O(E δ^(−2(k−1))). The same holds in x after dividing by x_i+y_i^(1/2) bounded below (equivalently use dx/dy≤1/(2a)).

For the paired weights use the polynomial y/(y_i^μ)∏_(j≠i)(y−y_j^μ)/(y_i^μ−y_j^μ), whose coefficient norm and derivative on the fixed interval are O(δ^−(k−1)). It isolates the μ weight. Its ν value differs from the paired ν weight by at most O(δ^−(k−1)) times the paired node discrepancy times total variation one. Consequently max_i|w_i^ν−κw_i^μ|≤C E δ^−(3(k−1)). If κ≤0, the first oriented weights are both ≥w_* and this error is bounded below by w_*; this gives the result directly. If κ>0, TV normalization implies |κ−1|≤Σ_i|w_i^ν−κw_i^μ|, and combining location and weight errors gives the stated bound. For k=1 there is no gap dependence: the ordinary Gaussian point ratio has strictly negative derivative in R from the strict covariance formula, yielding a fixed-width Lipschitz lower on the compact location interval.

## Robust first-anchor triangle for the log-squared coefficients

Assume h>0, put v_j=M_j(μ) and d_j=[M_j(ν)−M_j(μ)]/h. For j≤3k both are uniformly bounded, since moments are fixed-degree polynomials of bounded parameters. The positive-power Lagrange tests also give max_(1≤j≤k)|v_j|≥c δ^(k−1), by total variation and the coefficient bound above. Choose a fixed sufficiently small c₀ with T=c₀ δ^(k−1)≤ that bound and T<1. Let Q be an integer satisfying (k−1)(Q−2k−1)>P, for instance Q=2k+P+3. Use thresholds τ_j=T^(Q^(k−j)); take p≤k to be the first index with |v_p|≥τ_p, and write τ=τ_p. Every v_j for j<p has |v_j|<τ^Q. Put u_j=d_j−(d_p/v_p)v_j, so u_p=0 and |u_j|≤C/τ for j≤3k. For κ=1+h d_p/v_p the previous projective moment bound gives max_(q≤2k)|u_q|≥c δ^P.

Let F be the maximum absolute value through order 3k of the log-squared Taylor block of the normalized cross-product H/h, H=D_μ N_ν−N_μ D_ν. That block's coefficient at degree r is
  Σ_(j=1)^(r−1) ℓ_(N,j)ℓ_(N,r−j)(ρ_j−ρ_(r−j)) v_j u_(r−j),
since subtracting a scalar μ does not change a wedge. At r=p+q, 1≤q≤2k, q≠p, the j=p term is a fixed nonzero coefficient times v_p u_q, by distinct slope signatures. Entries j>p use already lower u indices, while entries j<p cost at most C τ^(Q−1) by their threshold and the global u bound. Induction through q=1,…,2k (with u_p=0) therefore gives
  max_(q≤2k)|u_q| ≤ C τ^(−2k)[F+τ^(Q−1)].
The constants use only finitely many exact ℓ and ρ. The term C τ^(Q−1−2k) is ≤(c/2)δ^P by the choice of Q and sufficiently small fixed c₀. Thus F≥c δ^P τ^(2k)≥c δ^E0, where
  E0 = P+2k(k−1) Q^(k−1).
The exponent is intentionally coarse. This argument controls arbitrary close anchor strata without dividing solely by a first nonzero moment that could approach zero.

## Quantitative continuation gives a Lipschitz, not Hölder, lower in parameter distance

On the fixed three-turn contour neighborhood in the log coordinate from the Sobolev proof, H/h is uniformly bounded, not merely H. Indeed H/h is the wedge against μ of the divided difference (ν−μ)/h of the parameter-dependent amplitudes; these amplitudes and first position/weight derivatives are uniformly bounded on the fixed analytic contour charts, by the exact A+log B representation and the positive compact annulus. The same holds on the fixed right-half-plane charts joining to the measured width interval. On that interval |H/h|≤C d_P/h because both amplitude pairs are uniformly bounded; omitted simultaneous-zero points have exactly zero wedge.

The fixed-geometry two-constants and disk-chain argument gives F≤C(d_P/h)^θ for some fixed 0<θ≤1, unless d_P/h is already bounded below by a fixed constant, in which case the desired power bound is automatic. For an explicit geometric choice of θ, take a small square in w=log z anchored on an inner subsegment of the measured interval and contained in the initial right-half-plane strip. On its normalized coordinates |X|<d,0<Y<d, the harmonic barrier cos(πX/(2d))sinh(π(d−Y)/(2d))/sinh(π/2) is nonnegative with zero sides/top and bottom ≤1, hence supplies a positive explicit interior starting exponent θ₀. Continue from a small disk inside that square along a finite chain of length J of fixed-radius disk charts in the log domain to the three fixed circle lifts. The three-circle inequality with radii r,2r,4r on successive overlapping disks reduces the exponent by at most a factor two per step; θ=θ₀ 2^(−J) is a valid geometry-dependent choice. Interpolation in three log translates and Cauchy extraction through order 3k complete the bound on F. No contour approaches z=0 as δ changes.

Combining with the algebraic lower yields
  d_P ≥ c δ^(E0/θ) h.
This explicit but conservative polynomial is uniform through signed-mass zero and distinct moment-anchor strata. Only continuum interval observations were used in the continuation; no quantitative claim about a fixed sparse grid or a matching optimal gap exponent follows. The collision examples in earlier notes remain separate lower obstructions.
