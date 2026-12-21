# Sharp two-coefficient identifiability for the exceptional rays, and a finite-jet flat ambiguity

All quantities refer to the same fixed source labels, graph normalization and parameter u=ρ². Write D/u formally as C0+C1 u+C2 u²+… . The complete Borel-germ injectivity theorem is an inverse theorem **inside this specified three-dimensional Gram family**, not a prescription for choosing the completion of an arbitrary formal series.

## Three exact shapes with identical finite data and different physical flat sectors

Normalize the three exceptional rays by B=q(b_source)=1:
`
Q1=[[1,−1/2],[−1/2,1]],  Q2=[[2,−1],[−1,1]],  Q3=[[3,−3/2],[−3/2,1]].
`
The just-certified absolute values a_j=−C1(Q_j)>0 lie respectively in
`
(.6605829,.6605836),  (.7494018,.7494026),  (.7712335,.7712342).
`
Define explicit scaled shapes `Qhat_j=Q_j/a_j`, using the exact radial-integral definitions of a_j and their reproducible rational intervals. These are three distinct SPD matrices. The exact scaling D_(κQ)(ρ)=κ^−1 D_Q(sqrtκ ρ) gives **identical** C0 and C1=-1 for all three, with no rounding in this assertion. Their C2 coefficients are exactly C2(Q_j)/a_j² and lie in the three disjoint certified intervals of the injectivity receipt: (2.55851,2.55852), (2.33839,2.33840), (2.23716,2.23717).

For each separate shape subtract its own full convergent analytic model (the sum of its own complete germ). The nonzero physical remainder has leading form
`positive constant · ρ^γ exp(−P/ρ)`
with γ_j = (3/2,5/2,5/2) respectively, and P_j=2π λ_j sqrt(a_j), where λ_2=1 and λ_1=λ_3=2/√3 in the unscaled normalizations. Consequently the squared dimensionless action (P_j/2π)^2 has disjoint certified intervals
`
j=1: (.8807772,.8807782), j=2: (.7494018,.7494026), j=3: (1.0283113,1.0283123).
`
These bounds follow simply by multiplying the a_j bounds by 4/3 on the hexagonal rays. Thus the exact common initial perturbative data cannot fix even the leading flat action or its fractional power within this small family. This is an ambiguity at **finite jet order** only: the complete germ, and in fact just the next coefficient C2, distinguish the three cases. The actual physical amplitudes themselves already differ at algebraic order ρ^6 and are not being claimed identical through all orders below their exponential discrepancy. The exponential comparison refers to the residual after removing each matching *own* analytic model.

## Sharp finite identifiability and a robust threshold in this subfamily

In the union of these three positive rays, the two nonconstant coefficients C1,C2 suffice to recover the exact Gram: their ratio C2/C1² identifies the normalized ray, then the negative C1 fixes the positive scale. One nonconstant coefficient never suffices across the union, as the explicit triple above proves (indeed it can be matched at every negative C1 value). On any ray fixed in advance it does suffice. This uses coefficient data in a fixed u convention, not a fit from observations at finitely many radii.

The finite recovery is also quantitatively stable: if C1 and C2 are directly observed each with relative error at most 1/200, the observed ratio differs by a multiplicative factor between (1−1/200)/(1+1/200)^2 and (1+1/200)/(1−1/200)^2. The ratio displacement is <.040 throughout the certified bands, less than half the smallest interband gap (> .101). Thus midpoint separators identify the ray robustly, and the inferred scale from C1 has at most 1/200 relative error. This stability assertion is strictly about direct already-extracted low-order coefficients, not about obtaining them from noisy measurements or evaluating an exponentially small effect.

## What finite data cannot generally establish

On any open three-dimensional SPD region, C1 and C2 alone cannot be injective, irrespective of numerical accuracy. Both coefficient functions are continuous (the uniform finite radial/stencil expansions establish this). If a continuous map Q↦(C1,C2) were injective on an open set, appending a zero third coordinate would give a continuous injective map into R³ with image in a plane, contradicting invariance of domain. Thus there exist distinct Q matching the first two nonconstant coefficients even away from the exceptional rays. By complete-germ injectivity they disagree at some higher order, but this topological argument by itself does not claim their flat actions differ; the concrete exceptional triple above does.

Conversely complete-germ injectivity and continuity of each coefficient imply a qualitative compactness guarantee, not a numerical conditioning theorem: on any compact SPD set and for every Gram tolerance η>0, there are a finite order N and a coefficient tolerance ε>0 such that two Grams there with first N coefficients ε-close must be η-close. Otherwise choose pairs remaining η apart with their first n coefficients 1/n-close; take convergent subsequences, then continuity gives equal complete germs for distinct limits. This supplies neither a single finite globally identifying order on the full SPD family nor a usable relation of N,ε to η. In particular it does not reconstruct the exponential accuracy in physical amplitude from a fixed finite noisy jet.

Within each single fixed Q the analytic/median comparison and actual graph still have the same complete asymptotic coefficients and can differ by a flat correction. Knowing the perturbative germ and that the model is this specific Gram family may identify Q, but does not make the actual graph equal to the median or replace the independent exact Fourier residual. There is no assertion here about all quantum field theories or general resurgence uniqueness.

## Verification links

The [cold-replayed entire-ray coefficient intervals](torus_full_borel_germ_gram_injectivity.md) fix the three scale constants, and the [hexagonal flat terms](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/f8c282b3b17abbb70e65eeba972ed87f2b5a2e1d) and [exceptional square flat term](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/cbf42b4dbe1fd7d7084d6a2711655a8a4f9c15e7) fix the actions and powers before scaling.
