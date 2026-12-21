# Actual third-scale negative saddle in the exact C coordinate

Consider the same corrected four-terminal physical profile as h=b−1→0⁺ near the exact lower finite-pin constant crossing. Put L=log(1/h), λ=(1−t)/h and use the actual normalized finite-part constant as coordinate
`c=C/(h^(7/2)√L)`.
On each fixed bounded c-interval containing 0 and the threshold below (or any bounded subinterval of the resulting chart), for all small h there is an exact finite fold at a single `c=c_fold(h)`. Its exact asymptotic threshold and phase are
`c_fold(h) → κ=32√2/(81√π); −hL ξ_fold → 9/8`.
The complete actual root count in this range is:
- c≤0: one simple negative and one simple positive root;
- 0<c<c_fold(h): two simple negative and one simple positive root;
- c=c_fold(h): one negative ordinary double and one positive simple root;
- c>c_fold(h): one positive simple root only.

At c=0 the negative root has hLξ→−3/8 and the other would-be root has already escaped to −∞. No assertion is made about complex roots or regimes where |c| diverges with h.

## Smooth exact C coordinate

The exact lower C crossing has `λ_C=1/3+1/(3L)+ν_*/L²+o(L^(−2))`, with the constants in the second-log proof. The matched normalized finite part satisfies
`C/h² = D_h/π+O(hL)`, and its λ derivative is `∂_λ C/h²=−(2/π)L[1+o(1)]` near this chart. This derivative can be taken in the same proof: at x=0 regular Taylor subtraction is analytic in λ; in the logarithmic endpoint transform the only leading derivative is a_0′ L, with a_0′→−2. Uniform remainder differentiation has the same O(hL) scale, since ∂_λ(1−qx)=O(h) and the normalized tilt derivative has bounded relative size O(h/(h+1−x)). The parameter derivatives of the finite polynomial weights have the corresponding exact endpoint orders. Thus c is an analytic pin coordinate for each h>0 and bounded c admits a unique nearby λ, with `∂_c λ=O(h^(3/2)/√L)` and `∂_t C∼(2/π)hL>0`. It follows that the λ expansion and all bounded-phase and positive-phase conclusions of the second-log proof apply uniformly: exactly one simple positive outer Bessel zero; the bounded and negative phases are controlled separately below.

## Negative minimum and no unobserved tails

For s=−ξ>0, set S=sF_s(−s). On 1≤s≤A L, with any fixed A, the matched moderate term `−a_0 E_(−s)[−g]/π` is positive of order at least L^(−5/2) in S/h², while C/h²=O(h^(3/2)√L) and the analytic matching error is O(hL). Thus S>0 there and on the bounded lower ray.

For s≥A L, use the exact negative endpoint expansion together with its differentiated form:
`S = C−2K₁s^(−1/2)−(2/3)K₂s^(−3/2)+O(h²s^(−5/2))`,
`K₁∼4h³/(9√π); K₂∼−h²/(2√π L)`.
The differentiated remainder of order r is O(h²s^(−5/2−r)) for r=1,2, from the same incomplete-exponential moments differentiated before integration. On x near 0, the normalized weights have all finite derivatives O(h²) uniformly in this chart; x≥1/2 is exponentially suppressed with uniform integrated O(h²) weight, because the possible log term is a_0 L=O(1). The same coefficient bounds hold after one λ derivative with at worst an additional factor L in the exponentially small part. Therefore, on compact v=hLs>0,
`S/(h^(7/2)√L) → c−A v^(−1/2)+B v^(−3/2)`,
`A=8/(9√π); B=1/(3√π)`,
uniformly in bounded c and C² in v. One c derivative and its first v derivative also converge: the C term contributes exactly 1 and the other terms vanish by ∂_c λ=O(h^(3/2)/√L), ∂_λ K₁=O(h³), and ∂_λ K₂=O(h²). Uniform estimates follow from the same analytic endpoint expansions.

The limiting function has one ordinary minimum at `v_*=3B/A=9/8`, with second derivative A/(2v_*^(5/2))>0 and minimum value c−κ, κ=(2/3)A/√v_*=32√2/(81√π). The C² convergence and the implicit function theorem give one and only one nearby scaled critical phase, and its actual minimum height rises strictly with c. Thus it vanishes at a unique c_fold(h)→κ. No additional negative roots can lie outside this chart: in the far small-v range A L≤s≤v_low/(hL) the positive s^(-3/2) term dominates both bounded c and the negative s^(-1/2) term (the remainder is smaller by O(L/s)); in the far large-v range the derivative S′ is strictly positive uniformly, with limit C. The intermediate compact v interval has strictly decreasing/increasing slope on the respective sides of the simple critical phase. These observations account for the far tail even when c→0 inside the bounded c chart.

Thus the left profile S starts positive, decreases through a unique possibly negative minimum, and rises toward C; before the tracked decreasing region it is strictly positive, so no other roots are possible. If C≤0 there is one descending negative crossing and no ascending finite crossing, if 0<C below the saddle there are two, and above the saddle there are none. The double at the saddle is ordinary because the v curvature is positive and C varies strictly with t. The single existing positive root completes the actual counts.

One further physical constant follows from the exact pin coordinate:
`t_fold−t_C ∼ (κπ/2) h^(5/2)/√L = [16√(2π)/81] h^(5/2)/√L`.
This is an exponentially smaller shift in the log-tuning coordinates than the fixed ν-ray differences. The proof uses the exact second-log moderate density and the exact negative K₂ corner replay already staged; the new scaled constants can be checked by one symbolic line, not a simulation.
