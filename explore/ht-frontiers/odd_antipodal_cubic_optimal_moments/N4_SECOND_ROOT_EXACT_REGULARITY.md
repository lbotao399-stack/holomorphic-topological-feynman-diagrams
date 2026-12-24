# N4 second symmetric root: uniqueness, regularity and opposite crossing

This is a separate exact derivative certificate for the second original signed N4 half-power tune. On c=cosθ∈[.145,.146], the stripped A₀ scalar 9J₅−J₃ is strictly increasing, with explicit derivative lower bound 53528333485425513492800130944/2^96. Its exact endpoint signs are opposite, so the root is unique and simple **in this bracket**. The already proved whole-bracket A₁<0 ([the actual three-halves branch proof](N4_SECOND_ACTUAL_THREE_HALVES_BRANCH.md)) yields first physical ε^3/2. No assertion is made about additional roots outside this bracket.

## Directed value refinement

Use the exact global Taylor-subtracted semicircle formula and near-one Gauss continuation of the preceding proof. In the inner integration use fourteen dyadic rings, each divided into 24 panels, and keep the first [0,2^−14] cell as a direct interval. Use forty even Taylor remainder terms and the same Cauchy bound (now exponent 80). The middle and far coordinates use 192 panels each, with the same positive exact degree-16 quadrature and complex panel majorants. The near-one log-series may stop early once the next-tail upper 400(n+1)w^n is below 10^−15; this is checked with directed arithmetic and is bounded by the existing analytic coefficient estimates. All other analytic and dyadic rules are unchanged.

The refined exact A₀ endpoint intervals have numerators [−18044432446693536940410466,−18018375215329872315046669] and [43928797121387518596589355,43954841992956299931227775] over 2^96. For interpolation use thirteen rational Chebyshev-like nodes in normalized coordinate t=(c−.145)/.001. Let B be the affine secant through the dyadic floor-midpoints of the two exact endpoint intervals. Its exact slope enclosure is [61973223388183613891637132480,61973223388183613891637133263]/2^96. At every interpolation node the residual f−B, f=9J₅−J₃, has magnitude at most 29058455812824397434822/2^96 by the directed value evaluation.

## Rigorous derivative interpolation

Let I denote degree-12 Lagrange interpolation on the rational nodes. Independently bound the derivative Lebesgue function Σ|L_i′(t)| by directed product-rule interval evaluation on 1024 closed t cells. The exact resulting upper is 22817710804108543550379430397322/2^96. This derivative is with respect to t; divide by Δc=.001 for c derivative. Thus |(If)′−B′|≤Λ′ max_node|f−B|/Δc.

The analytic c-disk argument in [the actual three-halves branch proof](N4_SECOND_ACTUAL_THREE_HALVES_BRANCH.md) gives |f|≤2·10^12 in radius R=.02 about .1455 (the separately bounded J integrands give <1.11·10^11 for each J). For the degree-12 Taylor polynomial P about the disk center, on the real bracket let ρ=.0005/.02=1/40. Its remainder satisfies E₀=Mρ^13/(1−ρ) and derivative bound E₁=(M/R)ρ^12(13−12ρ)/(1−ρ)^2 by the Cauchy series. Since I reproduces P, |f′−(If)′|≤E₁+Λ′E₀/Δc. Subtracting these two rigorous errors from the secant slope gives the asserted lower numerator. No derivative is estimated by comparing only a few nearby values.

As a supplementary localization (using the same node residual bounds), the ordinary Lebesgue function computed by product interval enclosure has numerator upper 206544550422990271960906896750/2^96. Compare f to B using ordinary interpolation and the E₀ tail; then the exact root is enclosed by dyadic numerators [11511037412105815457039129502,11511233337755405660140497138]/2^96, approximately [.1452897183,.1452921912]. This localization is not needed for the derivative test.

Since dc/dθ=−sinθ≠0, the actual angle Jacobian has rank one. Reflection and swapping the direct labels show midpoint skew φ is tangent, as for the first symmetric root. The local regular real-analytic tuning branch persists at small nonsymmetric φ and retains A₁<0. Along the symmetric path the two certified roots have opposite crossing senses in c: this lower-c root increases through zero; the high-c root near .9015 decreases. The positive equilateral c=.5 sample stays positive under small skew and separates the two local branches within the small-skew strip. This is not a global count.

## Literal standalone derivative checker

ASCII LF with one final LF, 11660 bytes, SHA-256 `8d0a070ebb3cd243f74dac0c3eac5bfc480fef3332f8b029c2a35cc0188cd440`. All acceptance decisions are exact BigInt intervals; bounded runtime is minutes.


Run `node check-n4-second-root-regularity.cjs`. Cold replay reproduced the whole-bracket signed derivative bound. Optional bracket refinement uses `python check-n4-second-root-localization.py` after the exact node enclosure check.
