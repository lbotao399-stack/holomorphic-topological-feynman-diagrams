# Two actual opposite-chord DN amplitudes without conductance gate

This extends the uncut DN theorem to a physically different pair of cores, not by a width extrapolation. Keep DN ears, NND exterior, both odd sites and passive ear hol source. The new cores in order (01,02,03,12,13,23) are **(N,D,D,N,D,D)** and **(N,D,D,D,N,N)**. They have strict sign opposite to the two previously named equal-chord DN cores, without a conductance gate, at the same finite h_B=B tanh with B=2^128 A and positive old0 support [A/4,A/3]. The old1 even nonnegative bump may have any nonzero support entirely within 0≤|x1|/|x0|≤2, for example |x1|≤A/2. Reversing the exterior NND to DDN reverses these signs. The two other opposite-chord DN labels compete rather than add; they are not signed here.

## Named reinforcement, not dominance

The positive DN back-image sum in the old-star gauge means the corrected real factor has common sign times positive M1 for each pure ray. The old-core decomposition is F=ab E+(a+b)P+g(a−b)R. The two labels just named are respectively (a,b,g)=(+1,−1,−1) and (−1,+1,+1), with e=−1,k=+1 in the established parity census. Thus ab=−1 and g(a−b)=−2: they are exactly −E−2R, with no P term.

The opposite-chord physical R=C101 chart has Wick on old0 after passive switching, as audited in MIXED_EAR_UNCUT_ND_OPPOSITE_CHORD_ADDENDUM.md. At the common original star times (1,3/2,3/2,3/2,3/2,1), evaluated with the same hol source and exact passive covariance at x0=x1=0, the bare conditional Wick expectations of C110=E and C101=R are −81/10000 and −81/20000, respectively. Both bare magnitudes retain one sign on the entire shape chart by the known active conditional covariance and positive native mixed prefactor. The exact same-star calculation fixes the relative orientation independently of any convention on reflected native real gauges. Thus when the integrated Wick bracket is positive R has the same sign as E, and the two named labels reinforce both with character −.

## Positive linear-limit Wick factor and bounded finite transfer

In R set a=P_var/α, c=d/α, and λ=l/G=2(a−1), with G=α/(8R_nat). The two Gaussian dimensions use A_±=a+w²±2cw, |c|<1; one pure back ray contributes D=A_±+rL², L=1±w. At M1=1 the radial Gamma(1/2) integral gives Wick bracket
  1−λ/(2D) = [1+w²±2cw+r L²]/D >0.
This is an exact definite sign for every positive shape, r and w≥0. It is also enough for absolute control with finite B: 1+λ/(2D)≤2. Near w=1, the estimate of the pure Gaussian prefactor is uniform. For w≥1/2, in unnormalized shape variables
  α A_−=α(1−w)²+4R_nat(l+t w) ≥ R_nat,
  α A_+=α(1−w)²+4[lR_nat+w(1−tlR_nat)] ≥ 2(1+l²R_nat).
The second inequality uses min(1,w)≥1/2 and 1−tlR_nat>0. Therefore √R_nat/(α√A_±)≤2 uniformly in this range, since max(t,l)≥1/2. For w≤1/2 use A_±≥(1−w)²≥1/4 and the integrable K√R_nat/α cap. This is exactly the scale envelope required for the finite-width perturbation in MIXED_EAR_UNCUT_DN_NAMED_SMALL_RATIO.md, including through w=1. It bounds the v-integrals with Gamma orders 1/2 and 1/4 for the passive marker and likewise its Wick correction, without needing the finite marker to pointwise preserve the integrated Wick sign.

On 0≤w≤2 the physical deviation of the mixed contribution including its factor two from the reinforcing linear-limit one is <2^16(x0/B)^(1/2)/|x0|<2^-48/|x0| at the stated B. The actual finite-B active DN ray lower remains >2^-22/|x0|, as in the already audited direct positive comparison. Thus the two terms together have the opposite active sign throughout the prescribed support. One need not control the sign of the actual R correction separately. All common exterior and unfolded physical factors are those of the earlier named theorem.

Replay: `node MIXED_EAR_UNCUT_DN_OPPOSITE_REINFORCEMENT_REPLAY.js` gives the exact original star Wick comparison, two actual labels and the radial covariance identity diagnostic.

## All four opposite DN cores on an explicit low-ratio band

A different comparison signs the other two opposite DN labels too, for a narrower band. With DN ears and NND exterior the full four are
  (N,N,N,N,D,N), (N,D,D,N,D,D), (N,D,D,D,N,N), (N,N,N,D,N,D).
All have the relative active sign ab=− on 0≤w≤1/128, with fixed finite B=2^56A, old0 positive support in [A/4,A/3], and a nontrivial nonnegative even old1 bump in that ratio range (e.g. |x1|≤A/512). Exterior reversal flips the signs. Although the two discussed above already have a broader band by reinforcement, this narrower theorem is new for the other two. No gate is inserted.

Use the positive scale-integrated linear R factor (D−(a−1))/D^(3/2) derived above. Here a=P_var/α≥1 and r is the ear conductance divided by old ordinarily effective conductance. Since |c|≤1 and L=1±w,
  D≥(1−2w)(a+r),  D−(a−1)≤(1+w)²(1+r).
Also a+r≥max(a,1+r)≥a^(2/3)(1+r)^(1/3). Thus a pure mixed ray is bounded by
  [(1+w)²/(1−2w)^(3/2)] · (1+r)^(1/2)/a.
Its r measure is r^(-1/2)/(1+r)^5, so integrate with B(1/2,4)=32/35. The only additional native shape quantity needed is
  J_R=∫ ŴK(y,z) √[y(1−ty)/t] /a dy dz,    a=1+4 z² y/t.
The guarded replay MIXED_EAR_UNCUT_DN_OPPOSITE_DOMINATION_REPLAY.js gives J_R<0.018739728<19/1000 over the full shape domain; it reuses exactly the established positive phase bounds and capped old native cells, and multiplies by the monotone upper 1/a_min on every box. The omitted z tail uses 1/a≤1 and the existing K cap. It does not need two-sided knowledge of the native phase. Since that inherited time law includes the sourced split, multiply by the same exact 4/5 for the passive ear. With positive DN back and old1-fold weights, the physical coefficient prefactor is 4/π times this time factor (four rays and the common single-ray 1/π after Gamma(1/2) integration).

In the active channel, at w=0 the q,r integral exactly gives E(0)=8/(189 |x0|): multiply the prefactor 1/(3π^(3/2)), the four equal rays, Γ(1/2), and the Dirichlet integral Γ(3/2)Γ(1/2)Γ(7/2)/Γ(11/2). For w≥0 each active Gaussian precision is at most (1+w)²(1+q+r), so E_lin(w)≥E(0)/(1+w). In the specified band the mixed scalar multiplier (1+w)²/(1−2w)^(3/2)≤(129/128)²(64/63)²<17/16. Consequently the physical linear gap obeys
  |x0|[E_lin−2|R_lin|] >
  (8/189)(128/129)−2·(16/(5π))·(32/35)·(19/1000)·(17/16) > 2^-8,
using π>157/50. The strict rational comparison is an exact replay assertion. Since the competing labels are −E±2R this dominates both signs; the reinforced pair did not need this bound.

Now use the earlier bounded-marker absolute errors per pure phase: the mixed perturbation including multiplicity is <2^16(x0/B)^(1/2)/|x0|, and the active perturbation is <2^10(x0/B)^(1/2)/|x0| in this compact band, by integrating the corresponding positive Gamma envelope without Wick. The sum is conservatively <2^17(x0/B)^(1/2)/|x0|. At B=2^56A and x0≤A/3 this is <2^-11/|x0|, smaller than the explicit gap. Thus all four actual **finite-marker** opposite DN amplitudes are strictly signed. These statements do not settle the two outstanding equal-chord DN competition signs.
