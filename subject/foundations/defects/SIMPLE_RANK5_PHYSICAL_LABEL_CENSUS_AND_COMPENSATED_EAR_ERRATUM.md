# Rank-five physical label census, compensated-ear sign audit, and exact duplicate winners

Use the actual fixed-source simple single-ear rank-five graph with edges in this order:
(01,02,03,12,13,23,0s,s1,ru,u0,r0).
N=+1, D=−1. Orient the edges as written, with r the fixed positive root. Integrated vertices 0,1,2,3,s,u have outdegrees 4,2,1,0,1,1. This note uses the verified signed-fold parity condition, not a gauge choice for the physical labels.

## Complete parity solution

Choose independent physical chord labels α=χ12, β=χ13, γ=χ23, e=χ_s1, z=χ_r0, using the direct gauge tree (01,02,03,0s,ru,u0). The 32 and only 32 parity-compatible assignments are

  (−αβe, αγ, −βγ, α,β,γ, e,e, −z,−z,z).

Indeed the profiles at s,u each have outdegree one, so the labels on each of their two incident edges agree. Parity at old vertices 1,2,3 fixes 01,02,03 in order. Their product is e, which cancels the further e at 0; parity at 0 then requires χ_u0 z=−1. This derives all five independent bits.

Only exterior singletons ru or u0 survive the finite-width lower-chain isolation. In the chosen tree gauge both path edges are direct. The same-image high pair vanishes, so exactly the reflected exterior chord contributes. Therefore the whole grouped physical amplitude has the exact common multiplier z, and changing exterior (NN,D) to (DD,N) with everything else fixed **really does reverse the entire answer** (including if it happens to be zero). This is a different operation from changing the sourced ear itself.

## Public erratum: compensation of the sourced NN→DD ear halves the averaged coefficient without reversing sign

The old note SIMPLE_SOURCED_SINGLE_EAR_FINITE_WIDTH_SIGNED_PROJECTION.md correctly states the NN projection, the four parity assignments, and the individual native beta magnitudes. Its last compensated-sign claim missed the switch of the ear back image when reducing the active old core to its native lone-reflected-01 form. The four physical choices in that comparison, listing six K4 edges, then two ear labels, then three exterior labels, are:

| α=β | e | core | ear | exterior |
|---|---:|---|---|---|
| −1 | +1 | D D N D D N | N N | N N D |
| +1 | +1 | D N D N N N | N N | N N D |
| −1 | −1 | N D N D D N | D D | N N D |
| +1 | −1 | N N D N N N | D D | N N D |

Here γ=+1 and z=−1 throughout. For **each** of these four choices use the same native image vector
  (−,+,+,+,+,+,+,τ,+,+,−),
where τ denotes the native sign on s→1. Switch vertex 1 and no other vertex. The image vector in direct-tree gauge becomes
  (+,+,+,−,−,+,+,−τ,+,+,−).
The folded real-change orientation is −, because the switched vertex is integrated and has outdegree two. This sign is independent of τ and of the physical labels. In particular the native direct image (τ=+) is the TREE REFLECTED image, and the native reflected image is the tree direct one.

Dropping the common exterior multiplier z=−, all four label choices have αβ=+, so the tree weights are (e,+1) for (native direct,native reflected). Equivalently in native coordinates the weights are (−e,−1), and the real orientation switch restores the displayed tree weights. Thus the two NN choices each give (+,+), and the two DD choices each give (−,+), on the two native beta contributions. This includes the compensating change of old tree edge 01: its native label is −e, and it has no weight in the actual direct-tree representative. **All four physical choices and both image orbits are accounted for before integration.**

### Independent conditional Wick and rational check directly in tree coordinates

Let (d,s) denote respectively the endpoint difference and sum in tree coordinates, so X0=(s−d)/2. The active K4 precision is a d²+C s², a,C>0. This can also be checked directly by x1→−x1 in the singly reflected native real Gaussian; as expected, the stronger/lower precision is attached to the opposite residual in the two gauges. The direct-tree ear residual is d, and the reflected-tree residual is −s. Add the ear precision c to the corresponding diagonal entry. The updated covariance is diag((2(a+c))^−1,(2C)^−1) for tree direct, and diag((2a)^−1,(2(C+c))^−1) for tree reflected. Their mass ratios are sqrt(a/(a+c)) and sqrt(C/(C+c)). For any centered jointly Gaussian U,Q,

  E[sgn(U)Q]=sqrt(2/pi) Cov(U,Q)/sqrt(Var U).

Apply it with U=(s−d)/2 and Q=d or −s, and multiply by the appropriate mass ratio. The resulting moments are
  −sqrt(aC)/(sqrt(pi)(a+c)sqrt(a+C+c)), tree direct;
  −sqrt(aC)/(sqrt(pi)(C+c)sqrt(a+C+c)), tree reflected.
This checks directly that the sign-corrected positive magnitudes from the old note are assigned to different TREE branches than NATIVE branches. The old common Wick orientation converts the raw moments to the same signed orientation after the gauge flip. At C=1 the relative tree-direct moment is
  (3/pi) B(3/2,1/2) ∫_0^∞(1+s)^−9/2 ds = 3/7
via s=a+c, and the relative tree-reflected moment is
  (3/pi) B(3/2,3) B(1/2,7/2) = 1/7
via a=(1+c)t. Scaling a,c by C proves the identical ratios for all C>0. The dependent/marked endpoint sign is not assigned by hand in this computation; the two tree Gaussians enforce it.

The ratio of the two-label averaged physical DD result to the NN result is therefore

  [(3/7)−(1/7)]/[(3/7)+(1/7)] = +1/2.

For the original tents, their magnitudes remain 25/6048 and 25/3024, respectively, **with the same orientation sign**. The absolute two-average contrast is 25/6048, not 25/2016. At least one of the two individually matched label changes has contrast >=25/6048 by the triangle inequality. No assertion of an individual DD/NN sign flip follows from this average.

### Scope of the correction

Correct the final compensated-BC section and its old arithmetic replay check_sourced_single_ear_compensated_bc_contrast.py, as well as the HT_EXACT_REDUCTIONS.md bullet describing a compensated sign reversal. The older checker verified valid parity but inserted the native-reflected minus by assumption. The exact NN projection and finite-width magnitude 25/3024 are unchanged; compensated-DD magnitude 25/6048 is unchanged. The NN-only joint-width inversion, named NN coarea and explicit finite-width sign, normalized theta plateau inversion, and old NN response estimates do not use the erroneous ratio and are unaffected. The separate rank-six theta exterior or two-ear contrast should not be revised on this basis: switching one active terminal toggles both ear backs in the two-ear case, so the extra physical DD factor there is e²=1. No numerical data have been reinterpreted.

## Extra finite-R active DD positivity and exact named duplicate

For a second independent check of the **direction** of the DD projection, allow the width Gaussian at old terminal 1. In the native endpoint variables u=X0 sqrt(C),v=X1 sqrt(C), h=a/C, p independent Gamma(4,1), the compensated DD active positive-orientation weight is

  sgn(u)[f_lambda(u+v)−f_lambda(u−v)] exp[−R²(v/u)²],
  lambda=p/(1+h),  f_lambda(q)=q/sqrt(lambda+q²).

For fixed h<1 pair v↔−v at u>0. The bracket is strictly positive when v>0 and changes sign when v changes sign, while the Gaussian exp[−h(u+v)²−(v−u)²] is larger for the positive pair because h−1<0. The even ratio marker preserves the strict sign; simultaneous endpoint reflection includes u<0. Under h→1/h map (u,v) to (sqrt(h)u,−sqrt(h)v); the conditional normalized Gaussian, scaled lambda, and ratio Gaussian transform exactly, while the DD bracket flips sign. After pairing h and 1/h the weight 3/(1+h)^4 dh becomes the positive weight 3(1−h²)/(1+h)^4 dh on (0,1). Thus the compensated DD projected coefficient is strictly positive for every finite R. This is still a two-label projection, not a claim about the full named DD coefficient.

For individually named amplitudes, the passive swap 2↔3 preserves the fixed sources, the Gaussian at 1, the shared profile at 0, the ear and exterior, and equality of profiles at old passive sites 2 and 3. Its only reversed directed core edge is 23; on the oriented real–hol wedge the reversal factor is that edge's image sign. Hence the old tree-gauge coefficients with the 23 image reflected cancel in pairs **whenever α=β**, and the fixed ones with this image reflected vanish by their own reversal. The face grouping and all other profiles are preserved. It follows that, for fixed α=β, for either ear choice and either exterior choice, changing γ→−γ leaves the full finite-width result exactly unchanged. This is not a small-width approximation.

In particular a **second individually named NN winning label** is core (D,N,D,D,D,D), ear (N,N), exterior (N,N,D): it is α=β=−1,γ=−1 in the parity table. Its physical finite-width amplitude is exactly the one for core (D,D,N,D,D,N), ear (N,N), exterior (N,N,D) with γ=+1. Therefore the already proved narrow-Gaussian strict sign holds for each separately, over the same entire sufficiently-small interval, without needing to redo the conservative numeric width estimate. Retaining either core and changing exterior to (D,D,N) gives a further individually named strict opposite sign. This construction does not claim that all four names stay nonzero at arbitrary moderate widths. At the constant nonshared-profile tents, for each ear choice at least one of the two α=β cases has nonzero value (the average is strictly nonzero), hence at least four distinct full labels per ear choice by γ and exterior transformations, but that last counting statement does not identify the α choice.

The independent replay enumerates all 32 admissible labels, all four physical/native pairs under the switch, every passive swap sign and the two tree-coordinate conditional Wick/Beta moments. It makes no numerical graph-integration claim.
