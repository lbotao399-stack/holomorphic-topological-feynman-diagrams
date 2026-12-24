# Exact final bridge: the older minimum fold is the genuine small-h saddle

The formerly separate older named physical minimum fold (near b≈1.4 at t≈.408) is now rigorously identified with the genuine third-tuned small-ratio saddle. The proof is an overlap of literal exact ordinary finite double zeros, not numerical continuation or agreement of asymptotic scales.

## Final curved tube, t=.9935 to .99615

Use K∈[-1,1] as the affine normalized coordinate for k=t/(1+t), z=1/b. The z-center line has endpoints .985510,.99105 and gets correction
(1−K²)(−.00004775−.000002044 K+.000000144 K²−.000000013 K³+.000001867 K⁴).
The ξ-center line has endpoints −22.1413,−30.4471 and gets correction
(1−K²)(.97795+.23720 K+.05844 K²+.01535 K³+.00359 K⁴).
Take z halfwidth .000004 and phase halfwidth .025. Use phase weight exp(−λ(K)ξ), with
10^8 λ = 3887500−610500K+(1−K²)(50225+5228K+734K²+499K³+321K⁴).
All displayed decimals are rational data of an exactly checked curved tube.

At the initial t=.9935 face the centers coincide with the exact .9915–.9935 terminal tube centers and the halfwidths are smaller in both z and ξ. Thus the exact locally unique double zero of the new face is the old one even across a different weight. The final tube replay EXIT 0 on all seven independently checked sign fences. Physical F_z<−.0010834 and F_k>.0093448 imply strictly decreasing b(t) throughout. The normalized strict left/right weighted phase derivative signs have exact margins >4.66e−14 and >3.09e−14, positive weighted curvature >1.58e−12, and high/low ratio root-bracket margins >4.73e−9 and >3.66e−9. Thus every t has a unique ordinary minimum double zero inside the moving phase/ratio fence. Trimmed exact Horner polynomial model degree (7,56,10) has rigorously propagated physical error <2.05e−21; analytic tail <5.22e−18, sign guard 1e−15. Scalar moments use independently established complementary elliptic beta recurrence and exact rational interval error propagation. The raw physical numerator identity is rechecked.

## Exact endpoint membership, not extrapolation

At t=.99615 that tube's terminal face is z∈[.991046,.991054], ξ∈[−30.4721,−30.4221]. An independent exact rational membership replay verifies that its *entire* face satisfies α=1−z∈[.008946,.008954]⊂(0,.010], D=(1−2k)/α∈(1/6,13/50), and the quantified small-h rail 0<F<α/2 for the exact elliptic finite-part row. It certifies s0=−3g1/2∈(27.7117,27.8238), hence the whole phase face has s=−ξ∈[s0,1.5s0]. The full rectangle need not satisfy χ=C√s0/K_a<1 at every nonzero point. However the quantified endpoint proof gives strictly positive normalized height on this entire phase fence for every χ≥1 within the same F rail. Therefore an actual zero in the face has χ<1; F>0 gives χ>0. The finite tube's actual ordinary minimum double zero lies in the proven unique endpoint saddle fence at its own α and is thus precisely that saddle. This establishes literal overlap.

## Component claim and limitation

Earlier exact ordinary tubes join the t=0 algebraic endpoint to .9935, with the more recent .988, .9915 and .9935 joins all certified by exact nested faces. Appending the new final bridge and the quantitatively identified small-h tail gives one entire connected component of the full physical real discriminant F=F_ξ=0 in (b,t,ξ). Each point is locally the unique regular discriminant arc: (F_b F_{ξξ}) is nonzero for finite t-parametrized tubes and (F_D F_{ξξ}) is nonzero for the α-parametrized endpoint tail. Consequently the joined arc is open relative to the full discriminant. It is also closed there: the only unincluded limits are the excluded t=0 algebraic endpoint and α→0 with (b,t)→(1,1), ξ→−∞. Its finite portion after .796 has b'(t)<0, and preceding portions have much larger b, so restricting the endpoint tail to α≤α_at_join creates no ambiguity. A different component already known from the distant cusp/max/min analysis remains separate in the full variables.

This does not assert that there are exactly two components globally, that their images in the (b,t)-pin plane cannot meet at different phases, or any new total real-root count outside the previously proved local regions. The result is for this specific physical separated four-terminal source.

## Reproduction and prerequisites

The finite starting arc and first moving elliptic tube were verified through [the t=.988 segment](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/a4955443489acdcbf84a0247e2baebc391d34bfb). The endpoint fence is the independent [quantified small-ratio saddle](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/07dab2aaa5efaee90a8a48851182ad8b7f130446). The intermediate proofs through [t=.9915](older_minimum_elliptic_tube_09915.md) and [t=.9935](older_minimum_elliptic_tube_09935.md), and the [terminal inclusion](terminal_overlap_pin_099615.md), are in this directory. Run the four standalone Python verification scripts here with SymPy and NumPy. All were cold-replayed to exit status 0. The decimal diagnostic lines are not substitutes for their exact rational and integer assertions. The last two scripts for finite tubes may take several minutes.

