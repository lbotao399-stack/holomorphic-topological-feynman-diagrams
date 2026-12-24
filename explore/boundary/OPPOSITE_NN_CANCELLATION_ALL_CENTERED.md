# BOTH actual opposing NN labels are strictly negative at all centered Gaussian widths

The original NN cancellation core (N,N,N,N,D,N) with NN ears and N,N,D exterior is now strictly negative for every centered width L/A>0, in calibrated γ=+ orientation. The other opposite NN label was already fully covered in OPPOSITE_NN_CUBIC_ALL_CENTERED_CANCELLATION_PARTIAL.md. Here retain part of the active tail rather than throwing it away in the inverse-width comparison; this covers all 0<d≤1/20. Three small finite boxes then join to the previously certified d≥3/50. No shifted marker or arbitrary exterior generalization is asserted.

## The active inverse tail closes the entire small-width region

Use d=L/A and divide the physical centered amplitude by the positive factor (√π/4)d, an exact Gaussian inverse normalization. Its signed integral is ∫ f(w) G_d(w)dw/w with f=−E+2K, G_d(w)=E[p_tent(d|Z|/w)], Z~N(0,1/2). Since E|Z|=1/√π<4/7 (π>49/16), p_tent convex decreasing gives G_d(w)≥p_tent((4/7)d/w)≥p_tent(1/(35w)) whenever d≤1/20.

On the direct compact 0<w≤r=1/5 the previous certified signed pointwise f(w)<−.0134 applies. Its negative integrated magnitude, at the worst cutoff a=1/35, is at least
   .0134 ∫₀^(1/5) p_tent(a/w)dw/w
      = .0134[log(7/2)−5/4+3/7−1/49] > .00550 .
The last lower is checked rationally by retaining the first five positive terms of log(7/2)=2∑_{j≥0}(5/9)^(2j+1)/(2j+1). This compact part is not counted in the following tail bound.

On w≥1/5 the **active alone** contributes more than .07353 in the same inverse scale, with attenuation p_tent(1/(35w)). The new 2048-cell positive direct+reciprocal replay uses the existing full direct Jensen lower and reciprocal Jensen lower of the active NN ratio density. In the direct half start only at cells whose lower endpoint v is at least 1/5; put both inverse factor 1/w and attenuation at their favorable safe endpoints separately (lower 1/w at upper w, lower p at lower w). In reciprocal coordinate v=1/w, inverse factor is v and lower attenuation uses upper v. Thus no active compact part is double counted and every omitted positive cell is safe. Exact resulting lower is 1505987986081/20480000000000>.07353. For positive adverse mixed on this tail, use the already independently replayed .03951 cap on the **truncated inverse** without attenuation (OPPOSITE_NN_CUBIC_ALL_CENTERED_CANCELLATION_PARTIAL.md); multiplying by G_d≤1 retains the bound. The normalized signed sum is therefore strictly below
   −.00550−.07353+2(.03951)=−.00001 .
This proves all 0<d≤.05, not just a leading endpoint.

## Three final width boxes

Use the exact same rigorous raywise comparison and active tent integration as OPPOSITE_NN_CUBIC_ALL_CENTERED_CANCELLATION_PARTIAL.md, increasing the native grid to 64×128 for these short boxes. In units 10^−6, directed active lower at the left endpoint and positive mixed upper at the right:
   [.050,.052]: 23275 and 10870;
   [.052,.055]: 23871 and 11152;
   [.055,.060]: 24738 and 11605.
Each active lower exceeds twice its corresponding mixed cap. These three closed intervals join [.06,∞), so the original centered sign is now settled for both opposite NN labels without presupposing a sign of the full ratio density. The replay uses the exact 2048-cell rational inverse check and 64-angle mixed outward enclosure for each final width slab. No public writes were made.