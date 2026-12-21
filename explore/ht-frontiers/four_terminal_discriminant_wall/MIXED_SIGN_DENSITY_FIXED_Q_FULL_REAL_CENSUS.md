# Exact all-real phase census of the wider mixed-sign fixed-q arc

Fix q=162/215, z=1/b∈[79/100,161/200], and t=q/(1+z−q). Let z_* be the unique double-root pin identified in the separate ordinary-fold proof within 79713/100000<z_*<39857/50000. It belongs to the known older minimum component by literal chart overlap. Then:
- At every pinned z there is exactly one simple positive phase root.
- For z<z_* there is no negative phase root. At z=z_* there is exactly one double negative phase root. For z>z_* there are exactly two simple negative phase roots.
- The origin is never a root, and these are all real roots counted with multiplicity. The density has signs +,−,+,− throughout the whole arc, as checked separately in the fixed-q shape/mass proof.

This is an exact statement on the fixed-q physical line only. It does not locate complex roots or exclude unrelated components elsewhere in the two-dimensional pin domain.

## Strict all-negative-phase pin monotonicity

Use the corrected normalized source F_s(ξ), G(ξ)=exp(−ξ)F_s(ξ), S=(1+z)^5, and H(z,s)=S G(−s). Let H_n be its s-Taylor derivative at zero, and R_n the n-th derivative at zero of S exp(ξ)G″(ξ). In the exact normalized density identity, the factor S κ in the curvature transform equals
`96(1−z)z²(1+z−q)^3(1+z)^2√(1−q)`;
q fixed means both incomplete elliptic masters and P=Y² are independent of z. Thus, omitting the constant positive factor √(1−q)/π, differentiation in z gives the exact modified density
`D(u)= ∂_z [96(1−z)z²(1+z−q)^3(1+z)^2 rho(u)]`,
inside the same weighted curvature transform. The interchange under the integral is valid uniformly on this compact arc: rational coefficients are analytic there, and the only endpoint singularity at u=1 is integrable after multiplication by (1−u)².

The gradient replay symbolically differentiates P B′−P′B/2−P A, the numerator for the density's phase-independent u-derivative, and factors out strictly positive known factors on the interior. With the denominator oriented positively, the remaining polynomial is negative at u=0, strictly increasing on [0,1/10], and strictly positive on [1/10,1], by exact Bernstein coefficients. Thus D strictly decreases then increases. At u=0, the rational term in the differentiated incomplete-master expression vanishes because its numerator vanishes at zero; the remainder is a linear combination of two complete elliptic masters. Its exact sign is negative. At u=9/10, direct exact two-master evaluation gives D>0. Thus D itself has a unique sign transition, negative-to-positive. This is a theorem about the *pin derivative* of the normalized density, not a reduction of rho's genuine three changes.

The moment replay shows H_(0,z), H_(1,z), and H_(2,z) are strictly negative on the entire arc. H_(2,z)<0 means the negative earlier support of D already outweighs the positive later support after multiplying by (1−u)². Every additional factor (1−u) weights the earlier interval more strongly, so H_(n,z)<0 for all n≥2. The entire Taylor series then gives H_z(z,s)<0 for every s≥0.

## Exact negative-ray maximum and root count

At each n=1,…,12 the strictly decreasing pin function H_n(z) has a unique zero in its own rational bracket checked in the moment replay. The thresholds for n=2 through 12 strictly increase, and the threshold for n=1 exceeds that for n=2. Thus, at each fixed z, the set of negative coefficients in this initial part begins at n=1 or n=2 if nonempty and comprises one block. The moment replay also certifies (n+1)H_(n+1)−nH_n>0 for 12≤n<80 and H_80>10000(2/3)^78. With the uniform fixed-q mass bound and the same genuine three-sign density chord, all H_n for n≥80 are positive by exponential-test ordering. Consequently the entire s-series has at most two sign changes at every z and hence at most two s-positive roots counted with multiplicity.

At z=z_* the known double root uses up this cap; G(0)>0 and the positive far-left coefficient C>0 show H(z_*,s)≥0 throughout s≥0, with equality only at the fold. Since H_z<0, smaller z give strictly positive H for all s, and larger z give a strictly negative value at the fold phase. The origin and far-left positive sign then force two roots for greater z. Their multiplicities again follow from the cap.

## Exact right-ray uniqueness

The moment replay shows all R_n<0 for 1≤n<80 and −R_80>10000(4/5)^80. The uniform fixed-q density bound and the previous signed support argument show all higher R_n<0 too. R_0 may have either sign, but e^ξG″(ξ) strictly decreases for ξ>0 and a finite upper Taylor sum at ξ=2 is already strictly negative. Thus G is strictly concave for ξ≥2. Separately, an exact bounded-phase Taylor/Bernstein enclosure with an entire-series remainder proves F_s(ξ)>0 on [0,2]. The physical right tail is negative, so strict concavity gives exactly one simple positive root. G(0)>0 excludes the phase origin.

Both scripts use exact rationals and SymPy; the density scaffold imports NumPy only for unused old proposals, not any accepted bound.
