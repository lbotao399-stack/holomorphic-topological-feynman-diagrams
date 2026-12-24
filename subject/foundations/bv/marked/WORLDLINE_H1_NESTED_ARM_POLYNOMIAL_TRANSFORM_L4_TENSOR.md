# Nested short-arm moments and the complete quartic tensor of the nested four-loop graph

Use H=T=1 and the previously nonzero nested graph (simple representative 01 02 03 04 12 15 25 34 35): diamond core hubs 0,y and tips x,w, cross-tip path x→b→w, and extra path x→a→b parallel to its first segment. Ordered blocks (y,x,w,b,a), edges [y,x,y−x,w,y−w,b−x,w−b,a−x,b−a]. Define s=b−x, q=w−x, h=(x+w−y)/2 and A=z_a−(z_x+z_b)/2. In monomials below write s,q,h,y for their first holomorphic coordinates, except in Euclidean angular factors. This is exterior Leibniz contact before external graph weights.

## Closed nested polynomial transformation

The first a integration with its centered linear insertion gives iπ² u_s/|s|. In the subsequent cross-tip arm write p=w−x. For j≥0 its scalar radial determinant moment is
     
    M_j(p) = ∫ Δ(s,p) u_s z_s^j /[|s|⁴ |p−s|³] d³s,
    Δ(s,p)=(u_p bar z_s−bar z_p u_s)/2 .
     
The values, with phase-projected tails when needed, are
     
    M₀(p)=−π bar z_p/|p|²,
    M_j(p)=π z_p^(j−1) [u_p²/|p|²−1/(2j+1)]   (j≥1).
     
This gives the entire finite polynomial degree≤2 transformation, and j=3 used below follows from the same formula. To verify, Feynman-combine the asymmetric powers 2 and 3/2, giving shifted mean λp and isotropic perpendicular covariance with total moment 2π/|p|² and residual λ density λ^-1/2/2. The determinant annihilates the mean. In Gaussian pairing, either the determinant contracts with u_s (coefficient −bar z_p/2), leaving z_s^j replaced by λ^j z_p^j, or it contracts with one of the j holomorphic factors (coefficient u_p), leaving the top mean and j−1 hol means, again λ^j. No further contractions contribute: holomorphic-holomorphic and top-holomorphic centered covariances vanish. Thus the moment is (2π/|p|²)/(2j+1) times [j u_p² z_p^(j−1)−bar z_p z_p^j/2]. This gives both displayed cases. The second arm extraction and its holomorphic-real normalization multiply M_j by +iπ/2 (minus path wedge, −2i real conversion, Γ(3/2)²). Including the first arm, the core angular insertion with spectator z_s^j is therefore
     
    S₀(p)= +(π⁴/2) bar z_p/|p|²,
    S_j(p)=−(π⁴/2) z_p^(j−1)[u_p²/|p|²−1/(2j+1)] (j≥1).
     
This is a two-harmonic angular transform: after its holomorphic power, only the constant and the single axial quadrupole occur for j≥1; j=0 gives the degree-minus-one first harmonic. This formula does not purport to cover repeated nonlinear decorations on the same arm.

### Uniformity and phase-subtracted tails

For each fixed j, at large centered b-position ρ≥2|p| the pure internal determinant contains an explicit factor p and only one linear s factor. In the remaining radial/angular factors and polynomial, the common phase charge of z_s^j after allowing the determinant's one barred factor is at least j−1. For each term in the expansion around centered b, subtract the endpoint Taylor terms through degree strictly less than that charge (none for j=0,1); their angular integrals at fixed shell are zero. All derivatives of the radial radials and of the previously contracted first-arm angular symbol are uniformly conormal; the subtraction gains ρ^−(j−1) against the unprojected shell O(|p|ρ^(j−2)), leaving O(|p|^j/ρ). Terms using some z_p factors have fewer large-radius powers and require the corresponding smaller subtraction. At fixed Schwinger times the leading angular Taylor terms likewise vanish; absolute time-integrated differentiated Gaussian bounds give the same conormal powers, so one can interchange the time integration on the subtracted tails. This rigorously uses the Gaussian formula above even for j=2,3 when the unprojected tails would be divergent. Near one separated b endpoint hold its vanishing edge variable fixed when differentiating; the other factors, including the a-arm angular symbol when its argument is separated, have uniform symbol bounds.

For a differentiated large b-cutoff the raw internal shell is O(ρ^(j−2)). The internal anti-top slot count requires a bar differential from a primitive or from the radial cutoff derivative: in the latter case its coefficient supplies one positive phase unit. Thus the same at least j−1 endpoint Taylor gain applies, making the differentiated term O(ρ^-1) uniformly in fixed compact endpoint derivative seminorms. This also holds after removal of the a cutoff by the generic angular theorem; before that, its angular symbol bounds are uniform. In a full internal extraction, SO(3)-equivariance around p ensures that a smooth regulated scalar moment lies in the finite tensor span of z_p^(j−1) times the two axial scalars when j≥1, and bar z_p times a radial scalar when j=0: centered transverse tensors are isotropic, only one determinant direction contracts, and a complex holomorphic pair contraction is zero. The same shell estimates after scaling p to unit length bound the radial coefficients and all their derivatives. Hence after taking out z_p^(j−1) the j≥1 factors are uniformly bounded phase-neutral angular symbols, to which the canonical decorated-core theorem applies. In the j=0 sector used below, a factor z_p in the test cancels the negative degree and the remaining symbol is again bounded and phase-neutral. The other j=0 sectors are eliminated by an exact symmetry before taking limits, so no unproved product with S₀ is needed. This establishes equality to the canonically ordered and cutoff-independent exterior contact, rather than to a different bare or weighted mark integral.

## All surviving quartic sectors and exact tensor

The actual bivalent a swap forces odd A. Any A³ times a remaining linear is reduced by the exact cubic short-arm identity to A z_s²/4 times that linear. Thus use A s^j Q_(3−j)(y,h,q). The ordinary diamond hub swap is an even edge-character automorphism of the full nested graph and changes y→−y while fixing h,q,s,A. A further linear reflection is available even though it is not a vertex automorphism: exchange tips x↔w and set b→x+w−b and a→x+w−a. This exchanges the core paths (even edge permutation) and reverses every affected nested separation without permuting its two listed segments (H1 primitive reversal invariant), while the real and holomorphic determinant signs cancel. It sends q,s,A to their negatives and fixes y,h. The functional is invariant. Work at matched radial profiles and an invariant compact bump, allowed by the previously proved independence. Thus the core factor Q must be even in y, and its parity in q must be (j+1) mod 2.

The only possible representatives after both restrictions are
     
    j=0: Q=q y², q h², q³;
    j=1: Q=y², h², q²;
    j=2: Q=q;
    j=3: Q=1 .
     
For j=0 the q factor makes q S₀=(π⁴/2)(1−u_p²/|p|²), as required for canonical angular multiplication. For every representative define R=q^(j−1)Q, with the q division at j=0 legitimate in the listed sector. If C(R) is the bare direct-first diamond core contact and D(R) the exact double-tip-bridge decorated contact on its centered AB R witness, the nested response is
     
    Λ(A s^j Q)= (1/2)D(R)+[π⁴/(2(2j+1))] C(R),
     
including j=0. The bare core has C(z_x z_w)=−2iπ^(11/2)/3 and vanishes on all other quartics reduced here to core quadratics by the arm swaps; thus C(y²)=0, C(h²)=−iπ^(11/2)/3, C(q²)=+4iπ^(11/2)/3. The double-tip values are D(y²)=−4iπ^(19/2)(3π²−20)/315, D(h²)=iπ^(19/2)(17/45−π²/35), D(q²)=−4iπ^(19/2)/21. In units of iπ^(19/2), the full nested tensor table is therefore:
     
    (j,Q)                   coefficient
    (0,q y²)                −2(3π²−20)/315
    (0,q h²)                1/45−π²/70
    (0,q³)                  4/7
    (1,y²)                  −2(3π²−20)/315
    (1,h²)                  2/15−π²/70
    (1,q²)                  8/63
    (2,q)                   4/105
    (3,1)                   0 .
     
Every quartic outside these sectors is zero after symmetry or obtained by the A³ relation already stated. Hence this componentwise table determines the complete nested graph contact. No odd zeta or stronger channels are required for it, and no statement is made about arbitrary weighted marks or unrelated graph topologies.