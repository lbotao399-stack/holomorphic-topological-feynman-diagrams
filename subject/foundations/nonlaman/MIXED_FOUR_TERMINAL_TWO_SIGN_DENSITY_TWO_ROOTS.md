# A C<0 pin with two density sign changes but only two real H zeros

At the actual finite separated pin b/a=6/5 and t=b/c=7/10, the pushed phase density has **exactly two sign changes** despite C<0, but the original H has **exactly two simple real zeros**, not four. Both statements persist on an open neighborhood by strict bounds. The proof supplies a useful mass-domination criterion for ruling out four roots when density itself is not sign-definite; it does not assert the criterion holds at all C<0 pins.

## Exact density signs and mass dominance

Use the same stripped positive normalization as the previous pushed-density results and write f(u)=(1−u)^2ρ(u), the ordinary density for G'' with G=e^(−ξ)H. At this pin the moment-ratio bound m>53/100 (q=77/102>7/17, with exact positive-series check at the latter) yields A_poly+B_poly m>0 for A_poly=−8043/6250,B_poly=7684/3125. Thus C<0. The exact interval replay gives
ρ(.77)<0, ρ(.85)>0, ρ(.89)<0.
The all-pin two-turn theorem with C<0 caps density sign changes at two, so these are exactly two, and all positive mass is confined to (.77,.89). More explicitly, Z(.84)<0 and Z(.85)>0 put the sole local maximum of ρ in (.84,.85), since the density derivative starts and ends negative and has at most two zeros. The same replay proves |ρ'|<1/2 on [.84,.85] via the positive Bernstein certificate for (denominator)²Y²−4Z², and encloses ρ(.84)<.022. Hence ρ<.03 throughout its positive support. It follows that the positive mass of f has the bound
∫ f_+ ≤ .03∫_(.77)^(.89)(1−u)²du = .00010836.

On [.3,.4], ρ has no interior maximum since its unique maximum is later and any earlier turn is a minimum. Exact endpoint enclosures give ρ strictly negative throughout, with
−∫_(.3)^(.4) f> .0048499.
On each consecutive interval [j/100,(j+1)/100] for j=92,…,98, ρ is decreasing, so its exact upper enclosure at the left endpoint bounds the whole interval. Applying the exact weighted length of each interval gives
−∫_(.92)^(.99) f> .00015047.
The intervals are exterior to the whole positive support on opposite sides, and each separately has larger negative mass than the total positive mass.

The elementary **exterior mass criterion** is useful generally: if all positive support of an integrable real density lies in [u0,u1], and each of two negative blocks strictly to the left and right separately has negative mass magnitude greater than the total positive mass, its Laplace transform is strictly negative for all real parameters. For ξ≥0, compare the right negative block and the positive contribution after scaling by e^(−ξu1); the negative mass is weighted at least one and positive at most one. For ξ≤0 use the left block and u0. Other negative contributions only help. Thus G'' is strictly negative at every real phase here, despite the two sign changes of f. This criterion is stronger than the bare variation-diminishing allowance G''≤2 zeros at this pin.

## Actual H roots and rigor of quadrature

An independent exact binomial series for the finite rectangular H at ξ=0 shows H(0)>0 (in a positive scaling it exceeds .006; the interval midpoint renders .00626543596). The actual negative tail is negative by C<0, and the positive tail is negative by the nonzero top mark at this finite t. Strict G''<0 then gives exactly two simple real H roots. All signs and mass comparisons used above are strict and therefore remain valid nearby by continuous finite-pin dependence, the derivative two-turn theorem, and the same compact exterior block arguments.

For the density evaluations use ρ(u)=∫_u^1 A/Y+B(u)/Y and substitute x=1−z² in the integral, converting it to ∫_0^sqrt(1−u) 2A(1−z²) dz/√[(1−z²)L(1−z²)]; this removes the x=1 arcsine endpoint. A fixed 2,048-panel interval enclosure on z/sqrt(1−u)∈[0,1] uses outward rational Horner evaluation and integer square-root brackets, so it encloses rather than estimates each integral. The exact weighted lengths ∫(1−u)^2 give the mass bounds above. The H(0) calculation removes a positive √L(0) factor, expands the binomial parameter q through degree 100 with geometric tail, and integrates exact arcsine moments. No numerical sign scan is used in this certificate. The result forbids four roots at this explicit sign-changing-density pin and nearby, not throughout C<0; in particular it demonstrates that one cannot globally prove the C<0 case by asserting density negativity.

Replay the exact rational checks with `python mixed_four_terminal_two_sign_density_two_root_mass_dominance_replay.py`.
