# Four-loop diamond with two short arms on adjacent spokes: exact four-component tensor

This is simple connected V=6,E=9 graph with edge representative 01 02 03 04 05 12 13 24 35, H=T=1,L=4. The core is diamond with hubs 0,y and tips x,w. Attach one two-edge path from 0 to x via a, and one from 0 to w via b; these paths double two spokes from the same hub. Choose block order (y,x,w,a,b), oriented edges [y,x,y−x,w,y−w,a,x−a,b,w−b], and prior radial Ward/volume conventions. Set A=z_a−z_x/2 and B=z_b−z_w/2. The complete oriented exterior tensor on its four independent sectors is
     
    Λ(AB z_y²)                   = +4iπ^(19/2)/15,
    Λ(AB z_y(z_x+z_w))           = +4iπ^(19/2)/45,
    Λ(AB (z_x+z_w)²)             = +4iπ^(19/2)/45,
    Λ(AB (z_x−z_w)²)             = −4iπ^(19/2)/45.
     
The apparent cubic-arm sector obeys Λ[AB(A²+B²)]=(1/4)Λ[AB(z_x²+z_w²)]=0. These values determine the full contact in the stated orientation.

## Exact sector reduction

Each added bivalent-arm involution about its midpoint gives oddness in its own centered coordinate. Exchanging x,w also exchanges a,b, and the total permutation of edges is even, so the contact in the quadratic core sector is symmetric in x,w. Thus the only possible uncubic sector is AB times the four quadratics listed above. The symmetric cubic-arm sector is reduced by the established cubic arm identity (centered cubic equals centered linear multiplied by the squared endpoint holomorphic displacement divided by four). This proof includes its necessary tail phase subtraction and is valid when the core here is otherwise decorated, by the uniform decorated-current symbol bounds.

## Independent short-arm moments and exact values

The added short arms contract into (iπ²)² times the angular product u_x u_w/(|x| |w|); importantly these factors are on separate x and w variables, so the hub-only Ward integral factorizes at each fixed y. Define r=|y|, ℓ(x)=Δ(x,y)=(u_y bar z_x−bar z_y u_x)/2, and
     
    M_j(y)=∫ ℓ(x) u_x z_x^j /[|x|⁴ |y−x|³] d³x,   j=0,1,2.
     
For j=2 this notation uses the phase-projected convergence at large x explained below. Use the already audited Feynman combination of the two powers 2 and 3/2: shift x by λy with λ=1−t; the perpendicular real second moment is 2π/r² times a probability measure of density λ^-1/2/2 on [0,1]. Hence its first and second λ moments are 1/3 and 1/5. Pairing the ℓ coefficient with u gives −bar z_y/2 and with a holomorphic z gives u_y. Centered holomorphic self-contractions vanish and the centered u/z mixed covariance is zero, so in M₂ all possible four-centered-variable contributions vanish; the terms with two centered factors and two means are complete. It follows exactly that
     
    M₀=−π bar z_y/r²,
    M₁=(2π/(3r²))(u_y²−|z_y|²/2),
    M₂=(2π/(5r²)) z_y(2u_y²−|z_y|²/2).
     
For j=2 the leading radial x-tail at p=y fixed has ℓ(x) u_x z_x² of nonzero phase. Subtract the leading endpoint degree-zero form of the separated factor R(y−x) outside |x|≥2|y|; holding ℓ unchanged, the removed term integrates to zero in each annular sphere. Its remainder gains |y|/|x|, making this conditional moment integrable. The same subtraction can be done before the two-time Schwinger/Feynman integrations: absolute time integrals of one endpoint derivative gain the same inverse radius, and the removed radial angular mode is zero at every fixed time tuple. This justifies the displayed Gaussian moment rather than assigning a value to a raw logarithmic tail. Other near-edge factors at fixed y≠0 are integrable because ℓ vanishes when x=0 or x=y. The simultaneous large x,w region with comparable magnitudes is absolutely summable after the extracted determinants; when sizes differ, use the same conditional subtraction on the larger tip, with the other arm's zero/first moment absolute bounds.

For compact Ward cutoff derivatives on a very large tip x at fixed y, the raw pair has shell degree −1, and a possible z_x² gives O(R) before the internal cutoff derivative. The zero-endpoint leading term of this differentiated integrand again has nonzero common x phase: among its two anti/top primitives, supplying the internal top volume with the radial-cutoff one-form requires either a bar differential from a primitive (at most one barred contraction remains), or the cutoff's bar coefficient has phase +1. The extra angular u_x/|x| is bounded and phase-neutral; z_x² has charge +2. Thus that leading term vanishes, and the endpoint expansion at y=0 gains O(|y|/R), so the derivative error tends to zero. The other fully extracted tip moments are bounded by the previously proved uniform phase-projected symbol estimates; near compact y=0 the direct edge and the appropriate homogeneous short moments are integrable with the degree-two core test. One may use a product of separate large x,w cutoffs and then remove them one at a time with these same uniform estimates. The generic short-arm contraction theorem already covers the a,b cuts.

For the remaining hub integral at unit radius, put s=|z_y|² and u=u_y. The products entering the four core quadratics are respectively z_y²M₀², 2z_yM₀M₁, 2M₀M₂+2M₁², and 2M₀M₂−2M₁². Their angular means divided by π² are 8/15, 8/45, 8/45 and −8/45, using E(u⁴)=1/5, E(u²s)=2/15, E(s²)=8/15. In particular E(M₀M₂)=0, which proves the cubic-sector zero via the relation above. The common factor for these normalized means is +iπ^(19/2)/2: the direct-first core has the usual raw +i three-block phase and radial negative, multiplied by the added-arm factor (iπ²)²; absolute normalization is 8Γ(3/2)^5 · (1/2) ·4π ·π⁴ ·π² = π^(19/2)/2. This gives all four stated contacts with the actual edge-order phase. No weighted diagram extension is implied.