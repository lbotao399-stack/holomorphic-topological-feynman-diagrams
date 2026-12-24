# Exactly two original-H roots throughout a small-ratio, near-collision pin family

For the actual separated middle matched source put a=1, b=1+h, t=b/c=1−h, h>0. At every sufficiently small positive h, the original H has **exactly two simple real zeros**, both of positive phase and escaping to positive infinity:
h ξ_i(h)→v_i, with
0<v_1<(3−√5)/2,    (1+√17)/2<v_2<(3+√5)/2.
This is an all-real-phase statement along a full asymptotic finite-pin family, not an isolated continuity example. It proves no four-root onset on this path. No quantitative h threshold or other pin path is implied.

## Exact layer and its two simple zeros

Use mathcalH=E_arc∫₀¹ e^(ξ x r) Σ_j U_j(x)√L ξ^j r^j dr, absorbing the canonical phase factors (2/(1+b))^j into U_j, all other normalization positive and independent of ξ. Along this path L=1+ℓ(h)(1−x)/h with ℓ(h)=(2+h)(1−h)/2→1. At ξ=v/h positive let x=1−hX, r=1−hY. The normalized layer limit is
S(v)=lim_(h↓0) h^(-3/2)e^(-v/h) mathcalH(v/h)
=M0(v)/(12πv) [−(v+2)(v²−3v+1)+(4+v−v²)N(v)],
where M_j(v)=∫₀∞ e^(−vX) X^j dX/√[X(1+X)] and N=v M_1/M_0.
The replay obtains the four rational layer weights exactly as lim U_j(1−hX)/h^j, integrates Y (factor 1/v), and reduces the resulting rational X numerator to degree one by integration by parts with P=X(1+X), i.e. P q'+(P'/2−vP)q. The boundary primitives e^(−vX)√P q vanish at 0 and ∞. The resulting two master coefficients are −(v+2)(v²−3v+1)/12 and v(4+v−v²)/12, respectively.

Convergence is uniform with one v derivative on compact positive v intervals: e^(−v(X+Y−hXY))≤e^(−v(X+Y)/2) in the scaled rectangle, and the rational weights have uniform polynomial bounds there from the explicit denominators h+constant·(1−x). On X≤1/(2h) the square-root factor (1−hX)^−1/2 is harmless. Its complement is exponentially suppressed even after integration of that endpoint square root and powers of h^-1. Differentiation inserts bounded-degree factors and uses the same domination.

After w=vX, N is the mean w under e^-w/[√w√(v+w)]. It is strictly increasing in v by covariance with the strictly increasing score −1/[2(v+w)]. As v↓0 the denominator diverges logarithmically while the numerator is bounded, giving N→0. On the first interval 0<v<r_-=(3−√5)/2, zeros compare N(v) with the positive decreasing ratio (v+2)(v²−3v+1)/(4+v−v²), which goes from 1/2 to zero. This gives one simple zero. Between r_- and w_+=(1+√17)/2 both terms in the bracket are nonnegative with at least one strict. Between w_+ and r_+=(3+√5)/2 compare N with the positive decreasing ratio −(v+2)(v²−3v+1)/(v²−v−4), from +∞ to zero, giving one simple zero (its numerator is strictly decreasing there and its denominator increasing). Both terms are negative past r_+. Thus exactly two simple layer roots exist with the displayed brackets.

## Uniform phase exclusion outside the layer

The following coefficient bounds all follow directly from the exact rational rectangle along the pin path, with δ=1−x. The replay checks the degree orders and U0 leading numerator behind these bounds. Uniformly as h↓0,
|U0|≲h/(h+δ),   |U1|≲hx,   |U2|≲h x²(h+δ),   U3=−h³x⁵/12.
More specifically U0 is strictly negative for δ≤δ0 (δ0 fixed sufficiently small), and U0≤−c h/δ for h≤δ≤δ0. Indeed after factoring h its numerator starts −32(2δ+3h) with higher total degree, and its denominator is positive comparable to (h+δ)². After factoring h x or h x² respectively, the U1/U2 numerators start in total degree two and their denominators are comparable to (h+δ)² or h+δ. On x≤1/2 all U_j/x^j and their x derivatives are O(h), with analytic dependence across x=0. These coefficient bounds are signs and orders on fixed or scaled domains, not a uniform phase Taylor approximation.

For bounded real phase, the negative U0 collar h≤δ≤δ0 contributes magnitude at least c√h log(1/h) because its x weight is comparable to 1/(√h) times U0 there; source exponentials and t averages are bounded uniformly above and below. All other marks and any positive U0 outside the collar are O(√h), and the remaining inner collar U0 is nonpositive. Thus H is negative on any fixed bounded phase interval for small h.

For positive ξ≥1 with hξ→0, use the same negative collar but restrict to h≤δ≤min(δ0,1/ξ). There e^(−ξδ)≥e^-1 and ∫₀¹ e^(−ξ x(1−r))dr is bounded below by c/ξ. The negative contribution to e^-ξ H has magnitude ≥c√h/ξ·log(1/[h(1+ξ)]) up to a bounded constant within the logarithm. Other marks and any positive U0 contribute O(√h/ξ): on x≥1/2 use ∫₀¹ r^j e^(−ξx(1−r))dr≤2/ξ and √L/√δ≲h^-1/2(1+√(h/δ)), then the elementary exponential moments in δ with hξ≤1 give this bound separately for U1,U2,U3. Positive U0 is away from δ=0 and gives the same bound. On x≤1/2 the e^-ξ/2 factor and fixed-power ξ bounds suffice. The diverging logarithm fixes the negative sign for every sequence in this outer regime.

For positive v=hξ→∞, rescale the corner further by X=A/v,Y=B/v. The top mark yields
h^(-3/2)e^(-ξ) mathcalH(ξ)/v^(3/2) → −1/(12√π).
Indeed ξ³U3/v³→−1/12, L→1, and the two elementary moments of A^-1/2 exp(−A−B) give √π. Other marks have an extra inverse power of v by the bounds above, and the same compact/suppressed-complement argument controls the positive-axis integrals uniformly as h↓0,v→∞. This excludes zeros in the large-layer outer regime.

For negative phase ξ=−s with s≥1, the incomplete-gamma representation gives
s mathcalH(−s) = C + O(√h s^-1/2) + O(√h log(1/h)·(1+s³)e^(−s/2)).
To verify it, on x≤1/2 use the uniformly O(√h) normalized rational weight derivatives, cancel the leading finite-part gamma term by the exact x=0 signed ratio (1,−2,0,0), and keep the first-order Taylor error near x=0. On x≥1/2 the preceding U_j bounds give L1 norm O(√h log(1/h)) in the normalized arcsine expression; the incomplete-gamma tail contributes the exponential bound shown. Meanwhile the exact finite-part formula gives C∼−M0_pin/(6π) along the path, with M0_pin=∫₀¹ dx/√[x(1−x)L]∼√h log(1/h). Indeed A+B m∼16h² in this scaling and the common prefactor is asymptotic to −1/(96πh²), using m→1. The elementary logarithmic asymptotic of M0_pin follows by integrating over h≪δ≪1 with integrand asymptotic to √h/δ; equivalently split at δ=h and δ=δ0 then bound the bounded remainders. Thus this negative phase outer region is strictly negative for s above a fixed sufficiently large threshold and h small; the bounded phase exclusion handles the remaining negative s.

All potential roots for sufficiently small h must therefore lie in one fixed compact interval of positive v=hξ, by sequential compactness and the three outer exclusions. The uniform C¹ layer convergence and the two simple nondegenerate crossings of S give exactly one actual simple root in each sufficiently small disjoint neighborhood of v_i, and none in the remaining compact domain. This proves the full count and scaling along the stated path.

The same conclusion is locally uniform in a nonzero-width wedge: for some η>0 and h0>0, every 0<h<h0 and |y−1|≤η with t=1−hy has exactly two simple H zeros. The pre-specialization rectangle and layer weights in the replay are polynomial/rational in y with denominators uniformly bounded as used above when y stays near 1. In particular the two linear numerator coefficients controlling the negative U0 collar are strict at y=1 and persist; the top mark coefficient remains negative, and the leading finite-part sign remains negative since the scaled A+B row tends to 4(3y−1)(y+1)>0. The three outer exclusions are therefore uniform in a small y interval. On the resulting fixed compact positive layer window the limit varies continuously in y in C¹; shrink η so the two simple y=1 roots persist and no sign change elsewhere occurs. The same compact-convergence argument then yields the asserted wedge, with y-dependent limiting roots if y has a limit. No explicit η is claimed.

Replay the symbolic layer checks with `python mixed_four_terminal_small_ratio_collision_layer_exact_two_H_roots_replay.py`.
