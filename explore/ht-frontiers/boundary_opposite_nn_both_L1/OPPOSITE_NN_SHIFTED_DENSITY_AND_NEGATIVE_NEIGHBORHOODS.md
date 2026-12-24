# Physical shifted NN markers: finite nonzero interval and all-width offset wedge

For the two original opposite NN labels, with NN ears and original N,N,D exterior, use the calibrated directed branches (N,N,N,N,D,N)=−E+2K and (N,D,D,D,N,N)=−E−2K. Write d=L/A>0, a=ξ/L, and b=|ξ|/A. Both actual Gaussian amplitudes are strictly negative in either certified region:
   (i) b+(4/7)d≤1/35;
   (ii) |a|≤1/160 at every centered-base width d>0.
Moreover the physical signed marker density is strictly negative at every nonzero offset 0<|u|/A≤1/35. This interval uses the complete native and original exterior integrals; negative ratio endpoint signs alone would not imply it. No shifted sign beyond the stated regions (apart from independently known sufficiently broad/very-far regimes) or positive witness is claimed.

## Exact signed density for nonzero centers and endpoints

If f(w)=−E(w)±2K(w) is the signed folded absolute ratio density, the actual even old1 density for u≠0 is
   ρ(u)=(1/(4A))∫₀∞ p_tent(|u|/(Aw)) f(w)dw/w ,
where p_tent(x)=(1−2x)(1−x) on [0,1/2] and zero outside. For fixed u≠0 its support in this integral is w≥2|u|/A, so dominated continuity on compact off-zero centers follows using finite ratio total variation and a strictly positive minimum cut. At the pin the ratio density tends to C₀<0, as separately certified in NN_RANK5_OPPOSITE_CHORD_NEGATIVE_PIN.md. Thus
   ρ(u)=(C₀/(4A)) log(A/|u|)+o(log(A/|u|)).
To verify, insert f=C₀+o(1) below a fixed small ratio; the integral of p_tent(s/w)dw/w has log(1/s)+O(1), and the remaining ratio band contributes boundedly. This logarithmic singularity is locally integrable. Irrespective of it, at every fixed ξ≠0,
   lim_{L↓0} K(L,ξ)/(√π L)=ρ(ξ),
by continuity in a neighborhood of ξ, Gaussian approximate identity there, and exponentially small contribution away from that neighborhood times the finite signed physical total variation. This is an off-center limit for the actual physical marker.

For completeness the exact far density coefficients have distinct exponents. The negative-cubic branch (N,D,D,D,N,N) gives ρ(u)∼−A²/(7128 |u|³), and the cancellation branch (N,N,N,N,D,N) gives ρ(u)∼−A³/(46080 |u|⁴). Insert the calibrated ratios C₃=−160/2079 or C₄=−1/24 in the same physical density substitution x=|u|/(Aw): the moment multipliers are 7/3840 and 1/1920 respectively. These distant signs do not decide the intermediate residual density.

## Inverse-tent certificate on a finite displacement interval

Set s=|u|/A. On the direct compact 0<w≤1/5 both signed ratio combinations are strictly below −.0134 by the old pointwise inequality (indeed cubic is below −.0389). For any s≤1/35,
   ∫₀^(1/5) p_tent(s/w) dw/w ≥ log(7/2)−5/4+3/7−1/49,
because p_tent is decreasing and the right is the exact value at s=1/35. Thus the compact signed negative contribution to 4Aρ is of magnitude >.00550, by the exact five-term logarithm bound in OPPOSITE_NN_CANCELLATION_ALL_CENTERED.md. On w≥1/5 the separately directed active inverse lower with attenuation p_tent(1/(35w)) is >.07353, also as certified there. The positive adverse inverse tail is <.03951 for the cancellation branch, and for the cubic branch its adverse tail is ≤.00513/(1/5)=.02565, from the earlier exact whole negative-adverse comparison. Since 0≤p≤1, these upper bounds apply under the physical tent at all s under consideration. Both give 4Aρ(u)<−.00550−.07353+2(.03951)=−10⁻⁵. In particular this signs an actual nonzero displaced density interval without numerical sampling.

With a positive Gaussian width, normalize its physical amplitude by (√π/4)d. The effective inverse attenuation is G(w)=E[p_tent(d|Z+a|/w)] for Z~N(0,1/2). For d>0 it gives absolute Fubini even at the NN logarithmic pin, since G(w)≤5w/(12√π d) by the bounded Gaussian density. Jensen for the convex decreasing tent gives G(w)≥p_tent((b+(4/7)d)/w), since E|Z|=1/√π<4/7. If b+(4/7)d≤1/35, use this lower on the already signed negative compact part and positive active tail, leaving adverse mixed tail bounded by G≤1. The same strict margin proves region (i).

## Uniform fractional shift at every width

For d≤1/20 and |a|≤1/160, use the slightly more precise E|Z|<113/200, since π>157/50 and (113/200)^2(157/50)>1. Then E|Z+a|<113/200+1/160=457/800<4/7. The previous inverse argument applies at d≤1/20 without needing an NN inverse second moment, which could diverge.

For d≥1/20 use the complete centered certificate. In the normalized ratio scale (before physical factor 5/48), the strict centered negative margin is uniformly more than .000028: cubic active minus double Wick is >.02327−.02314=.00013 for d≥.05; cancellation has the explicit compared middle widths .05 through .92; after d=.92 the one-sided broad margin is at least
   .06117−2(.02654+.003708/(23/25)) > .000028.
The ratio total variation is ≤57/80: active mass ≤5/16 and signed mixed TV <1/5, as already bounded before folding in NN_RANK5_OPPOSITE_CHORD_EXPLICIT_CENTER_WIDTH_NEGATIVE.md. At an individual physical location the evenized shifted Gaussian differs from the centered Gaussian by at most a², since |(exp(−x²))″|≤2 and averaging the ±a shifts cancels the first derivative. The normalized actual amplitude therefore changes by at most (57/80)a². At |a|≤1/160 this is <.000028, so the complete actual Gaussian stays strictly negative. This is region (ii), uniform across the entire original width family rather than a separate unquantified continuity statement at each width.

All inequalities reuse exact directed centered or inverse-tail replays and explicit analytic comparisons. No public writes and no off-center numerical witness were used.