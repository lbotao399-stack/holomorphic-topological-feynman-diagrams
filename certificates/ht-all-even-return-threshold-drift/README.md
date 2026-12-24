# Both actual gauge entries move monotonically at every count

For the fixed-exterior signed even-return family, as r increases through all positive integers, the smaller gauge threshold g_first(r) is **strictly increasing**, and the larger gauge threshold g_second(r) is **strictly decreasing**. This is a statement about crossing the axis ξ=0 as graph count varies, not the separate monotonicity of each positive ξ branch at fixed r as g varies. It replaces a huge sufficient asymptotic count cutoff by a global actual theorem. It does not cover other graph families or variable exterior parameters.

Inputs are exactly the accepted T0, T1 and directly measured O5 scalar boxes and the immutable predecessor data in the [all-count phase certificate](../ht-all-even-return-physical-phase/README.md). No new quadrature, raw evaluation, or numerical root fitting. Write B(t,y)=G_t(0,y), t=1/r, y=1/g0, where B(t,y)=Σ_j c_j(t) E X^j y^j and X is the scaled uniform sum at each physical integer r. The centered moment expansion supplies exact polynomial coefficients in t also on formal real reciprocal cells. The combined affine rows suppress all artificial cancellation errors from subtracting J and normalized T1 independently.

For r=1,2,3,4, use strict disjoint directed rational brackets at the integer endpoints, after independently locating one low y and one high y axis crossing. Their exact witnesses are logged. For all r≥4, use count cells [4,5],[5,6],…,[17,18],[18,21],[21,25],[25,32],[32,42],[42,50],[50,∞). The checker finds y-brackets of two uniformly signed endpoints on the full closed reciprocal t interval of each cell. Those finite searches propose endpoints only; final signs are certified by tensor Bernstein exact coefficients and affine support. It verifies B_y>0 in every low-y bracket, B_y<0 in every high-y bracket, and B_t>0 independently in both. Hence each uniformly bracketed zero is unique and simple, and the implicit root y(t) is real analytic locally. Neighboring cells match at their shared **integer** endpoint by the all-count phase theorem (exactly one low and one high axis zero). No probabilistic model is assigned to noninteger counts.

Since g=1/y and t=1/r, dg/dr=y_t/(r² y²) with y_t=−B_t/B_y. Thus the high-y root (first gauge entry) gives positive dg/dr, and the low-y root (second gauge entry) gives negative dg/dr. This proof only needs the two local t-function branches, not a global statement about every zero at noninteger r. The strict integer comparisons at 1→2→3→4 join to the continuous formal branch comparison for r≥4. This new sign theorem also implies that the gauge interval with only one positive-source branch strictly shrinks with count, though it does not collapse: limiting entries are separated by the outward enclosures below.

## Asymptotic coefficients from the same verified data

At t=0 each bracket identifies a simple zero y0 of the limiting pure polynomial. The analytic implicit theorem gives y(t)=y0+y1 t+y2 t²+O(t³). Evaluate all following derivatives at (0,y0):
  y1=−B_t/B_y,
  y2=−[B_tt/2+B_ty y1+B_yy y1²/2]/B_y.
Consequently
  g(r)=1/y0−(y1/y0²)/r+(y1²/y0³−y2/y0²)/r²+O(r^−3).
The second coefficient is not substituted into the monotonicity proof. The checker uses exact rational derivative Bernstein enclosures over the limiting y-bracket and sign-aware arithmetic for these ratios. See the final directed rows in the replay log; their rounding is only outward at a thousandth. This is an analytic expansion for each actual fixed set of source coefficients, not a formal 1/r fit or an explicit global O constant.

## Independent replay

Run:
~~~sh
python3 replay_thresholds.py ../ht-all-even-return-physical-phase/phase_inputs.json threshold_windows.json
~~~

This independently converts shifted powers into tensor Bernstein coordinates, checks the two endpoint signs and both derivative signs on every frozen axis window, and rechecks strict disjointness of the early integer witnesses. The exact finite and limiting rational windows do not depend on floating values in the primary log.

The first threshold tends to a value in (0.258,0.276), with 1/r coefficient in (−2.001,−.384); the second tends to (252.449,257.206), with 1/r coefficient in (701.676,910.876). These are conservative outward enclosures from the exact directed interval calculation. The two 1/r² coefficients are also enclosed in the primary log but neither sign is certified. The expansion is local at t=0, with no uniform finite-r constant claimed.
