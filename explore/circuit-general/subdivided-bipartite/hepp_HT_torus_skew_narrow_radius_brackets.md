# Narrow certified brackets for the two skew-torus odd bulk reversals
For reciprocal Gram [[9/400,3/40],[3/40,1]], normalize T(ρ)=ρ⁴D_Q(ρ)/√detQ as before. There is a genuine crossing in each of (0.441,0.443) and (1.603,1.604). This sharpens existence only; neither global root count nor uniqueness within either bracket is claimed. Exact numerical replay [hepp_HT_torus_skew_narrow_radius_brackets_replay.cjs](hepp_HT_torus_skew_narrow_radius_brackets_replay.cjs). Its outward BigInt intervals including infinite lattice tails are:
- T(.441) in [0.0000177459288525586124,0.0000704222926763641154].
- T(.443) in [−0.0000796012693030307276,−0.0000264698703580676236].
- T(1.603) in [−0.0082128606573350473044,−0.0029862807941414080012].
- T(1.604) in [0.0024257873218966072771,0.0076695681842721912045].
The real-analyticity established in the earlier two-crossing note ensures actual sign changes at some roots in these intervals. Approximate raw zeros motivate the brackets but play no role in the certificates.

**Spatial inversion fold.** For each positive circle m write the summand as m²(u−v)/(A_+ B_+ C_- C_+), with A_+,B_+ shifted in the spatial lattice and C_± centered. Pair l=(u,v) with −l, replacing the summand by its averaged representative
ḡ(l)=½ m²(u−v)/(C_- C_+) [1/(A_+B_+)−1/(A_-B_-)],
where A_-,B_- use the opposite shifts. The program sums exactly 2ḡ over one of each pair; no cancellation is rounded prematurely. Because this kills the leading spatial odd numerator, sharpened bounds apply both to circle and horizontal tails. Work in the physical reciprocal cells of area Δ>1/8; their maximal radius is δ≤11/20. The lengths of the two spatial shifts are <11/10 and 1, respectively; put d=33/20 and note that |u−v|≤9(r+δ) for a point of radius r inside its lattice cell.

For h=(m−1)/ρ and tail m>M, all denominators exceed (r²+h²)/η with η=1+d/h+d²/h², including every intermediate between the opposite shifts. Differentiate the inverse product along the two shift paths. The mean-value estimate gives
|ḡ(l)|≤2(21/10)·9 m² (r+δ)(r+d) η^5/(r²+h²)^5,
for every point in the cell. The factor 2 includes the half-pair averaging; each step changes a squared norm with derivative magnitude ≤2(r+d). Integrating with division by cell area uses
∫(r+δ)(r+d)/(r²+h²)^5 d²r = π/(12h⁶)+(δ+d)5π²/(128h⁷)+δdπ/(4h⁸).
For ρ≤2 and m≥33, h≥16 and m²/(m−1)^2≤(33/32)^2. Substitution gives total at most 200ρ⁶/(m−1)^4 and hence omitted circle tail ≤200ρ⁶/[3(M−1)^3].

For any omitted cell with r≥R≥40, every spatial denominator along the same shift paths exceeds (r−d)²≥0.9r². The same derivative estimate, without retaining any mass, gives |ḡ(l)|≤2(21/10)·9 m²(r+δ)(r+d)/(0.9 r²)^5. Dividing by the cell area and integrating outside r≥R gives at most 600m²/R⁶, using ∫r^−8 d²r=π/(3R⁶). Thus for retained circle range m≤M the omitted spatial tail is ≤600(Σ_m m²)/R⁶. Bounds hold for the full folded lattice (using a half-lattice and factor 2 is identical).

The code takes the physical elliptical cutoff q(l)≤R₀² and one representative of ±l, with all omitted cells at radius r>R=R₀−1 since δ<1. For the first bracket use M=40,R₀=96 (111328 lattice representatives), for the second M=80,R₀=84 (85211 representatives). Each rational term is evaluated in integer denominator units 400a² for ρ=a/b, with exact signed numerator and one outward interval unit at scale 10²². The receipt lists both tails and exact finite bounds independently at all four endpoints. Elliptical cutoffs and the paired tail gain keep the lattice totals under seven million rational terms per endpoint.