# Local isosceles opening continuation of the positive Haar onset

Let the true source be (0,r exp(iγ),r exp(−iγ)) with both legs kept equal and γ near π/4. There is an open neighborhood of the right onset point (r_*,π/4) in which a unique local onset radius r_c(γ) exists and is real analytic; r_c(π/4)=r_*. The positive Haar part in the same pinned prephase normalization has the local form
    I_+(r,γ) = (r−r_c(γ))_+^(9/2) C(r,γ),
where C is real analytic, strictly positive, and at the right onset has the previously checked value in (1.40024e−6,1.40026e−6). No additional angular branch can match the onset in this neighborhood except the exact four folded chart copies. This is a local conclusion for symmetric opening deformations; not a global first-onset assertion for γ away from π/4, and not a statement about perturbations breaking equality of the two legs.

Moreover the exact derivative obeys
    −.313797 < r_c′(π/4) < −.313792
per radian of half-opening γ (divide by 2 for derivative with respect to full opening 2γ). Thus widening the opening lowers the local onset radius.

## Compact angular exclusion before applying IFT

In folded ideal-angle variables α∈[0,π], θ∈S¹, define the apex-normalized signed score divided by sin²α, rather than dividing by the far gap. Specifically, use weights B_i(D_{i,+}D_{i,−})^(1/4)/β(H) and sum W_i^norm S_i/sin²α. This has the same sign at every finite placement. All D are bounded away from zero uniformly for nearby r<1. Each projected ℓ_i=(1/2)log(D_{i,+}/D_{i,−}) is analytically divisible by sinα near both endpoints: the D difference has an exact sinα factor and both D remain positive. Since cosh score differences start quadratically in projected gaps, the displayed normalized score extends analytically to the entire compact folded angular cylinder, including projected ties and both infinite-shear boundaries. The two endpoint values are the previously analyzed generic quadratic up to continuous strictly positive factors (the scaling does not divide by a possibly zero projected gap).

At the right onset the normalized score is strictly negative for every finite placement; at the two boundary circles it is nonpositive, with exactly the two symmetry-related zero directions in each, by the exact unique generic angular branch. Thus any compact complement of small neighborhoods of those four points has a strict uniform negative gap. Continuity on the compact domain plus this strict gap preserves it for all nearby (r,γ); no new angular branch outside those neighborhoods can reach zero or become positive. This argument is not based on uniform strict negativity of the raw score as v→0, which would be false.

## Local analytic branch and the exponent

Near one of the four directions use actual finite azimuth θ and τ=v², with the far gap nonzero after extracting its universal v factor. Let U be the normalized signed score with apex mark and g² stripped. At (r_*,π/4,θ_*,0),
    U=U_θ=0, U_θθ<0, U_r>0, U_τ<0.
The right derivative checks give these signs in the seed chart as well; changing to actual azimuth in derivatives at onset leaves signs unchanged because U_x=0 and the angular Jacobian is nonzero. Therefore IFT yields a unique local maximizing θ(r,γ,τ), its analytic envelope M, a unique analytic root r_c(γ) of M(r,γ,0)=0, and a simple analytic finite cutoff τ_c(r,γ)=0 at r=r_c with ∂_r τ_c>0. Strict concavity in the small azimuth neighborhoods and compact exclusion outside them prove the absence of any additional branch equaling the onset. The other three charts are exact copies: opening variation preserves conjugation of equal tips; the folded symmetry α↦π−α,θ↦θ+π and positive spectator carrier still apply, so all four match exactly rather than split.

The true prephase measure density in a local chart remains τ² times a strictly positive analytic factor times U, by the same exact Fermi carrier cancellation and evenness in v. The parameter-dependent Morse square in the azimuth, followed by integration over its positive interval, gives M^(3/2) times analytic factor. Factor M=(τ_c−τ)A(r,γ,τ), A>0, and substitute τ=τ_c t. The resulting τ_c^(9/2) times analytic positive factor proves the asserted exponent and analytic C jointly in (r,γ), with positive part on the lower side exactly zero within this local neighborhood.

## Exact opening derivative at the right critical point

At fixed ideal mid-angle θ in the principal chart, tip angles are α_M=θ−γ, α_F=θ+γ. At γ=π/4 and the pinned branch, α_M=φ, α_F=π/2+φ with x=tanφ. Let D_i=1−T cosα_i, B_i=T sinα_i/D_i, and leading weights w_i=k√D_i with k=β(R)√C/β(H). Set s=B_M/B_F, and label q_i and q_i′ as the exact generic normalized quadratic marks and their s derivatives. At fixed r,
    H_γ=2 sinh R/sqrt(C²+1),
    s_γ=s[−1/x+B_M+x+B_F],
    (log w_M)_γ=−(logβ)'(H)H_γ−B_M/2,
    (log w_F)_γ=−(logβ)'(H)H_γ+B_F/2.
The first uses cosh H=1+2 sin²γ sinh²R; the others follow from differentiating the positive Cayley denominators and cotangents. Therefore U_γ is exactly s_γ(q_A′+w_F q_F′+w_M q_M′) plus the differentiated weight terms. The maximizing angle derivative contributes zero to M_γ by stationarity. Exact directed Catalan beta derivative/shape check yields .1883007<U_γ<.1883027; divide with −1/U_r, U_r>.60007860, to enclose r_c′. The analytic shape continuation proof itself does not assume a numeric neighborhood radius; the derivative here is at the exact right point.

## Directed standalone replay

Exact rational interval arithmetic, freshly EXIT0; raw Python fence SHA-256 878318ceb8827c7c74af6da7ce0b56e534ce97c3ba458c7f5734f9ca88748447. All inputs r and x are the independently certified tight right onset enclosures.


Replay with `python 32-check-isosceles-opening.py`.
