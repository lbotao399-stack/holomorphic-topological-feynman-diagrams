# Onset factorization: first finite positivity can only enter from infinite shear

True right-source radius r. Combine the independently checked finite no-positive result through .531, the exact arbitrary-angle generic extension through .5315, and the finite aperture analysis below. It follows there is no finite positivity through .5315, while a finite positive witness exists at r=.531572831 and strict positivity into a left neighborhood of that witness along its fixed placement. Let r* be the infimum of positive-placement radii. Then
    .5315 ≤ r* < .531572831.
In the entire window [.5315,.5316], finite positivity exists if and only if at least one generic limiting quadratic is positive. Exactly at r*, every finite placement is strictly negative; positivity can enter only through the b=0 endpoint (infinite absolute shear), not by a finite interior fold. Quantitatively, for any positive placement with r>r* in this window,
    b² < 1500 (r−r*),
    4+|λ|² > 1.3924/[1500 (r−r*)].
This does not assert the set of positive radii is an interval or identify a unique generic maximizer, and is not a Haar claim.

## Uniform finite aperture reduction in the onset window

Use all actual sign/shape definitions and core tangent inequality from the finite .531 package. They extend without a generic-sign input up to r=.5316: enlarge T cap to .829 and corner t to [.6897,.6898], with the same four y caps (.18,.174,.172,.169), local marked weights low/high, and existing core/ordered chamber and tie exclusions. Exact scalar derivative bounds for all four σ bands still hold. The beta range remains .9495<k<.953 (monotonic lower preserved; exact new final upper guard included). Wrong geometry, projected ties, and near endpoint s slices are strictly negative irrespective of the generic sign.

Every possible finite positive is therefore in the residual toward-median chamber. Keep actual projected slope ratio σ=a_M/a_F fixed, put b=a_F and y=b², and write actual normalized signed score U(y)=N−kD (current apex weight and g² stripped). On the low, central and high σ strips, the already checked D_y>0 and exact widened N_y<−.008 imply U_y<−.008. On upper partial strip .52≤σ≤.55, N_y<−.038,D_y/a_m>−.03, with k a_m<1, so U_y<−.008 also there. This comparison follows the actual physical branch continuously to b=0 at fixed σ, with order unchanged and t increasing to T. Consequently U(b²)<U(0)−.008 b² at every nonzero b in the candidate chamber. Generic positivity obviously implies finite positivity for sufficiently small v>0 on that same transverse ray, by the exact transverse expansion. Conversely U(b²)>0 forces U(0)>0 at the orientation reached in the b=0 limit. The no-positive lower .5315 thus follows from the new exact generic check.

Gaussian/motivic periods play no role. The generic max over the compact input rotation circle is continuous in r (denominators positive for r<1). At r* it cannot be strictly positive (would give earlier finite positive by continuity), nor strictly negative (would leave a neighborhood with no finite positives by the equivalence). So maximum is zero. All aperture-excluded finite placements are strict negatives, and all remaining actual finite scores satisfy U(b²)<U(0)≤0. This proves no finite positive or zero at onset.

## Uniform explicit divergence bound

At b=0 and fixed σ∈(.39,.65), solve t=T=(σ−x)√(1+x²)/(σ+x²). Exact x>.06 using worst-case T=.829, and |x_T|≤(σ−x)/T<.795. For a_F=√A and a_M=√B one has |(a_F)_T|<.55, |(a_M)_T|<7.1, since A≤(1.36)²,B<1, 0<α=A_x/A≤1 and B_x/B=α+1/x. On these radii the elementary beta derivative gives 0<k_T<.5: lower d_R log k≥.909−.874/(1−.029)>0, and upper follows the same hyperbolic beta envelope. The limiting scores are q_A(σ),q_F(σ),q_M(σ), with |q_F|<.23, |q_M|≤.625. Thus |∂_T U(0)|<6 exactly, and |∂_r U(0)|<12 since T′<2. At r* every such physically realized b=0 limit is ≤0 since the global generic max is zero. Hence at any later positive point U(0)<12(r−r*). Combining with the uniform tilt decrement gives b²<1500(r−r*). Finally b=T sqrt(1−z²)/(S+t x)>.59·2/sqrt(4+λ²) (S<1.069, x<.374, T>.818; z=|λ|/sqrt(4+λ²)). This yields the explicit divergence estimate. Radius-monotone sign is not required.

## Dependencies and exact replay

The [finite .531 proof](19-finite-0531-extension.md) supplies the normalized loss score, chamber exclusions and core tangent inequality; the [generic .5315 extension](21-generic-05315.md) supplies the zero-aperture sign. The [positive finite witness](../k5_positive_placement_negative_haar/README.md) supplies the upper endpoint. Run `node 22-generic-05315.cjs` and `python 24-onset-aperture-05316.py`. The latter checks the aperture-only extension and explicit escape inequalities; it does not assert a generic sign through .5316.
