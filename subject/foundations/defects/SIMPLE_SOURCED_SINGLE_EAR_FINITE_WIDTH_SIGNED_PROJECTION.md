# A sourced single ear: exact finite-width physical projection on a simple rank-five graph

Build K4(0,1,2,3) and add one simple two-edge ear 0→s→1, with no attached K4 leaf. Attach exterior triangle r→u→0 together with r→0, only at old vertex 0. Fix real root A>0, fixed holomorphic positions zero, no antiholomorphic sources. The old graph has five real sites and eight edges, and the entire diagram has 11 edges and ordinary loop rank five. Set local old sources λ0=−3/2, λ1=1/2, λ_s=1, λ2=λ3=0, plus an exterior quotient hol injection +1 at site 0 with fixed root compensation; u is passive. Both ear labels N. Exterior labels (ru,u0,r0)=(N,N,D). In particular the exterior chord is **D**, as required by full physical parity at old site 0 for a single ear.

Take the shared old profile f0 even continuous supported in [-δ,δ], 0<δ<A, and all other old profiles identically one. Exterior g is bounded continuous even. For either of these old core labels
$$
 L_-=(D,D,N,D,D,N),\qquad L_+=(D,N,D,N,N,N),
$$
use the ordinary K4 edge order (01,02,03,12,13,23). The exact average of their two actual normalized finite-width physical responses has magnitude
$$
 \frac{5}{252A}
    \left|\int_{-\delta}^{\delta} f_0(x)[g(A)-g(x)]dx\right|.
$$
The same formula is the magnitude in the native lone-reflected 01 core (with both actual ear signs summed); label orientation is common. Thus at f0=tent_{A/2}, g=tent_A the average magnitude is exactly 25/3024, and some one of these two explicitly specified physical labels reaches at least that value. This is a finite-width response after joint Schwinger cutoff removal, not equality at finite cutoffs or an assertion which label wins.

## Outer prefix isolation, including parity

Any rooted low set reaching old sites first reaches 0 and violates its narrow support, and other mixed low sets fail signed matroid join unless singleton ru or u0. For every proper old-only admissible set, the projected high old determinant is square by E_old=2n_old−2 and has the old-only homogeneous radial kernel. The exterior 4×4 block uses all exterior directions and cannot fill that old null direction. The full unbalanced old collision vanishes by simultaneous reversal of all five old real positions: its eight real normalized rows acquire +1, but its spatial integration orientation −1. Thus only outer singleton ru and u0 remain. In each, the same-image high exterior pair vanishes, the opposite pair is a constant density of magnitude dx/(4A) by the established half-Cauchy pushforward with one real time slot, and the two low normal face orientations differ by a minus. Their common reflected chord weight is χ_(r0)=−1 in this physical instance, changing only the global sign of the combined [g(A)−g(x)] factor. This cutoff-removal argument requires only bounded profiles and δ<A.

At fixed x0=x≠0 in the remaining old graph, all other profiles are constant and one can use scaling with the first old time L, y0=x/√L and other y_i=x_i/√L. This gives the positive or negative standalone projective half-space, with no scale residue, and exactly one additional original real time slot (factor 2). The conditional block at x is even in x because four other real coordinates flip and eight old real rows flip together. Since the old projective signed integral has opposite half-space values by five-real-coordinate reversal, its integral against sign(x0) is twice its positive half. Hence its sign-marked normalized old value is exactly the fixed-x conditional coefficient, up to an overall orientation convention. No discontinuous physical profile is inserted: sign(x0) is a computational mark in the projective half-space identity, not an external test profile. Absolute integrability follows from the homogeneous old projective bound.

## Exact signed core via sourced-ear reduction

Use the sourced ear normal/hol split argument of SIMPLE_SOURCED_EARS_EXACT_NONARTICULATED_BLOCK.md. The real sign(x0) mark is independent of the ear passive normal y, so the odd y split term still vanishes. The hol split dα comes from its own row and carries γ s; this cancels the new Gram s factor. The old effective ordinary terminal load is F(α)=1+(α−1/2), with γ=1, and ∫_0^1F(α)^3dα=5/4. Relative to the native lone-reflected 01 core unweighted a-integrand, the conductance denominator once extra ear conductance c is added is T⁴=(a+C+c)^4. Its effective real row supplies c^(-1/2)dc/√π times endpoint residual Δ=x1−x0 or −S=−(x1+x0), and that residual's extra Gaussian exponent. For native 01 the conditional core Wick is independent of the endpoints. The base independent Gaussian endpoint coordinates S,Δ have precisions a,C and sign(x0)=sgn(S−Δ).

For the direct image the normalized signed Gaussian mark expectation with the extra exponent is
$$
 -\frac{\sqrt{aC}}{\sqrt\pi(C+c)\sqrt T};
$$
for the reflected image it is
$$
 -\frac{\sqrt{aC}}{\sqrt\pi(a+c)\sqrt T}.
$$
Indeed for any centered jointly Gaussian scalar pair X,Y, E[sgn(X)Y]=sqrt(2/π)Cov(X,Y)/sqrt(Var X); restore the modified endpoint Gaussian mass sqrt(C/(C+c)) or sqrt(a/(a+c)). Both have the same strict sign. Relative to the baseline reflected-a integral 1/3, their magnitudes are
$$
 R_d=\frac{3C^{7/2}}\pi\int
      \frac{a^{1/2} c^{-1/2}}{(C+c)(a+C+c)^{9/2}}\,da\,dc=\frac17,
$$
$$
 R_r=\frac{3C^{7/2}}\pi\int
      \frac{a^{1/2} c^{-1/2}}{(a+c)(a+C+c)^{9/2}}\,da\,dc=\frac37.
$$
For R_d integrate a first with B(3/2,3), then c with B(1/2,7/2). For R_r put R=a+c and take the split beta B(3/2,1/2), then integrate (R+C)^(-9/2). This is independent of the other old conductances, whose normalized base result is magnitude 1/9. Multiplying by total ear image ratio 4/7 and source factor 5/4 gives |O|=5/63. The exterior prefactor is 1/(4A). For the tents the endpoint difference integral magnitude is δ−δ²/(3A)=5A/12, hence the claimed 25/3024.

## Actual physical projection and orientation

Old parity labels L_± both have core-star product +1 at vertex0. After adding the sourced ear front 0→s, outdegree at 0 becomes even, requiring incident product −1. The exterior attachment chord r0 labeled D supplies exactly this sign. All other parity equations follow directly: the ear and broad u each have outdegree one and both incident labels N; terminal 1 only sees an extra entering N. Thus both are genuine parity-compatible folded amplitudes. In direct-star/front/outer-path gauge, the old passive vertex swap 2↔3 still preserves source and mark and cancels the same core characters as for sourced two ears. The old all-direct core has a translation-null wedge once the ear's exclusive total time slot is removed, independently of the computational sign mark. Therefore averaging α=β=±1 projects exactly onto the native reference with the ear signs summed; no assumption on the mixed terms is needed. Exterior chord D gives the same known sign on both compared core labels and both supported singleton facets.

## A compensated physical boundary-label change: corrected sign

Switch the two ear labels from N,N to D,D and the old direct tree label 01 from D to N. The exterior N,N,D stays fixed. This preserves physical parity at every integrated vertex. In the native lone-reflected 01 calculation, changing to the tree-direct gauge also switches the back image of the ear at vertex 1. Consequently the compensated tree weights on the **native direct and native reflected** contributions are minus and plus, respectively. The common orientations are unchanged. With the native magnitudes 1/7 and 3/7, the resulting ratio of the two-label averages is **+1/2**, not the originally posted minus sign.

For the stated tents the two averaged magnitudes are 25/3024 and 25/6048, with the same orientation sign. The absolute contrast is 25/6048. At least one matched physical label pair has contrast at least that value; this does not assert an individual sign switch. Changing the **exterior** labels from N,N,D to D,D,N instead reverses the entire grouped amplitude, as proved in the label census.

See the [full gauge and Wick audit](SIMPLE_RANK5_PHYSICAL_LABEL_CENSUS_AND_COMPENSATED_EAR_ERRATUM.md) and its [exact replay](check_rank5_physical_labels_and_compensated_ear_erratum.py). The original NN projection and its finite-width normalization are unchanged.
