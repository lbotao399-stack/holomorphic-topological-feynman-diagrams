# Positive old1 marker functional for the two original DD tent labels

Keep exactly the two named actual DD amplitudes of DD_ORIGINAL_TENTS_ALL_GAUSSIAN_CENTERS.md, with their specified original exterior tents and all native conductance integrations. Let h be a nonnegative measurable profile on the signed **physical** old1 real coordinate x1. If h is nonzero on a set of positive Lebesgue measure, then its amplitude is strictly positive for every A>0 whenever it is finite as specified below. This includes every nonnegative nonzero h in L¹(R), every bounded nonnegative nonzero measurable h (even if not integrable), and a larger explicit weighted class in the resolved formulation. No other original labels or exterior profiles are being asserted.

## Exact old-marker representation and reflection

Write h_e(u)=[h(u)+h(−u)]/2 for u≥0. The simultaneous real reflection (x1,x0)↦(−x1,−x0) preserves the old covariance Gaussian, the Wick weight, and the compensated ear sgn(x0)[f(x0+x1)−f(x0−x1)], and the original exterior tents are even. Only h changes, so averaging the two reflections replaces h by h_e exactly. With w=|x1/x0|, unchanged normalized signed folded ratio measure μ_± and original p(x)=(1−2x)(1−x) on [0,1/2] (zero beyond), the actual physical linear functional therefore is
   K_±[h]=(5/48)·(24/5) ∫ μ_±(dw) ∫₀^(1/2) p(x) h_e(A w x) dx
          =(1/(2A)) ∫ ν_±(dw) ∫₀∞ p(u/(A w)) h_e(u) du,
where ν_±(dw)=μ_±(dw)/w is the signed inverse ratio measure and A is the physical exterior width. The factor is fixed, for instance, by h=1 giving (5/48)∫dμ, or by the known Gaussian normalization. The old1 profile multiplies the fully resolved integrand only: it leaves the native Gaussian/ear eliminations and source weights unchanged.

Independent uniqueness check if one starts with the already verified Gaussian-marker formula: the old-marker amplitude of bounded h is integration against a finite signed physical pushforward in x1, by the unpaired absolute ear/Wick/native mass estimates and finite exterior mass. The ratio formula on the first line also defines a finite signed physical pushforward, since μ is finite. Equality on all Gaussian centers and all widths implies equality of these finite signed measures: integrate those equalities against any compactly supported continuous test function in the center, normalized by the Gaussian mass, then shrink the width and use the uniform approximate-identity limit. Thus equality holds for every bounded Borel marker, without assuming that one can approximate h itself by positive Gaussian mixtures. For unbounded integrable resolved profiles use the explicit absolute pushforward bound below or the monotone bounded truncation definition.

## A strictly positive, explicit one-variable physical density

Define T_±(s)=ν_±([s,∞)). The directed all-center proof gives
   T_±(s)>35/10^6 for 0<s≤1;     T_±(s)>1/(750 s³) for s≥1.
For v between 0 and 1/2, −p'(v)=3−4v>0, and the layer-cake identity is p(u/(A w))=∫₀^(1/2)(3−4v) 1_{w≥u/(A v)} dv for u>0. Thus
   K_±[h]=(1/(2A))∫₀∞ h_e(u) P_±(u/A)du
          =∫_R h(u) ρ_±(u)du,
   P_±(s)=∫₀^(1/2)(3−4v) T_±(s/v)dv,
   ρ_±(u)=P_±(|u|/A)/(4A).
For every s>0, P_±(s)>0: each positive-v cut probes a strictly positive inverse tail. The value at zero can be chosen by continuity (P_±(0)=ν_±((0,∞))>0); an ordinary function concentrated only at one null point is still the zero marker. Consequently h≥0 nonzero a.e. in the sense of a set of positive measure implies strict K_±[h]>0. Gaussian centering is irrelevant to this positivity, and no signed-marker positivity follows.

An explicit lower valid uniformly in s>0 is
   P_±(s)> [min(1,s^−3)]/128000.
For s≤1 retain v∈[1/4,1/2], where the cut s/v is ≤4 and hence T>1/48000; the v weight has mass 3/8. For s≥1 every cut is ≥1, giving P> (1/(750 s³)) · ∫₀^(1/2)(3−4v)v³dv =7/(240000 s³), which is stronger. Thus the physical density dominates [min(1,(|u|/A)^−3)]/(512000 A). This quantitative statement applies to both actual original labels in their positive orientation; the prescribed exterior reversal changes its sign.

## Fubini and the nonintegrable case

For h∈L¹, H_h(w)=∫₀∞p(u/(Aw))h_e(u)du is bounded increasing in w and has a finite positive limit, so absolute Fubini follows from finiteness of |ν|. For bounded h, even if ∫h=∞, use H_|h|(w)≤||h||∞ A w/2 (a cruder support bound is enough), and ∫w d|ν|=∫d|μ|<∞. Thus the same Fubini identity holds for all bounded measurable profiles and the physically resolved linear functional is finite. In particular h=1 is included and produces the original positive constant-marker amplitude.

More generally let h be measurable with
   ∫_R |h(u)| min(1,(|u|/A)^−3) du <∞.
The folded density endpoint asymptotic f_±(w)=C_{+,±} w^−3+o(w^−3) and ν finiteness imply |ν|([W,∞))=O(min(1,W^−3)). Replacing T by |ν| upper tails in the layer cake therefore gives P_abs(s)=O(min(1,s^−3)) (for s≥1 use ∫v³(3−4v)<∞). Hence all displayed Fubinis are absolute **after the physical sign folding / ratio pushforward** in this larger weighted class. The resolved extension then accommodates all locally integrable profiles of growth O(|u|^γ), γ<2, as one example, even though some are neither bounded nor L¹. The universal positive lower shows this weighted condition is also necessary for a nonnegative marker to produce a finite resolved amplitude: if the weighted integral diverges, monotone bounded compact truncations of h have responses tending to +∞. Do not confuse this compensated, signed-folded extension with a claim that arbitrarily unbounded h permits absolute Fubini in the unfurled pre-compensation raw real integral.

## Useful density tail and scope

The previously certified positive endpoint also gives T_±(s)~(C_{+,±}/3)s^−3 and hence P_±(s)~(7 C_{+,±}/960)s^−3, by dominated integration in v. The old-marker functional is therefore represented by a finite **positive** physical measure with strictly positive continuous density, decaying as |u|^−3. Positivity applies to every nonnegative integrable or bounded Borel old1 profile with the original exterior tents; the weighted extension is stated only after the resolved sign fold. A signed effective exterior weight can break monotone shell ordering (as in the earlier engineered crossover), and this proof says nothing about other named boundary labels.
