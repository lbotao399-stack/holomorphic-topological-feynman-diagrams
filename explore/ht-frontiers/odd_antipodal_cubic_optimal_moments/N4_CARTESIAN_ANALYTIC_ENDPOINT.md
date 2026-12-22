# N4 open-antipodal endpoint is analytic from the symmetric chamber

For the actual signed N4 symmetric triangle, set c=cosθ, e(c)=(1−c)/(1+c). The two direct pins are exp(±iθ), and the rear subdivided pin is −1. Let J_(2R)(c) be the original weighted radial finite part without dividing by its group normalization, and F=9J₅−J₃. Then F has a holomorphic extension to |c|<1/64 agreeing with the physical c>0 branch near zero. Its value at zero is the actual open-antipodal finite part. A conservative explicit consequence is F<0 for 0≤c≤2^(−36). This is not a sign claim in the remaining low-c gap.

## Exact y disintegration and the radial convention

Write X=Re Z, Y=Im Z. The shares are t_rear=(c−X)/(1+c), t_±=[(1+X)/(1+c)±Y/√(1−c²)]/2. The absolute Jacobian from (X,Y) to (t_+,t_−) is 1/[2(1+c)√(1−c²)]. On substituting Y=L u, L=√e(c)(1+X), the weighted simplex integral is
J_(2R)(c)=[4(1+c)^(5/2)]^−1 ∫_(−1)^c (c−X)^−1/2(1+X)^2 ∫_(−1)^1(1−u²)^1/2 [X²+L²u²]^−R du dX.
This equality first holds in the common absolute-convergence range of R and then by radial analytic continuation. Beta integrating u gives (π/2)D^−R·₂F₁(R,3/2;2;L²/D) with D=X²+L². Euler’s transformation at R=s+1/2, s=1,2, gives (π/2)D^−1/2 |X|^−2s H_s(1−w), where w=X²/D and H_s was the same semicircle function used in the interior certificates.

To justify this specialization as distributions rather than just on X≠0, apply the generic Gauss connection formula in a punctured R neighborhood of s+1/2 before taking the limit. The local terms are analytic functions of X plus |X|^(1−2R) times analytic functions of X, with meromorphic coefficients in R. For fixed 0<c<1/64 the moving share factor is analytic on a smaller X neighborhood of zero; the X-distributions |X|^(1−2R+2m) are regular at R=s+1/2 since their exponents are even, not negative odd. Connection poles cancel between overlapping powers; their derivatives produce exactly the log terms in the specialized Gauss formula. Thus the resulting X finite parts are the same radial continuation. At c=0, the one-sided factor shifts local exponents by −1/2, also avoiding poles at the target R. Alternatively equality at c=0 follows by the already established radial-limit continuity in [the open-antipodal certificate](N4_SECOND_ACTUAL_SYMMETRIC_A0_ZERO.md). No arbitrary multiplication of distributions at the boundary is used.

## Exact cancellation and convergent analytic tail

Fix a=1/8, b=1/4. Split X at −a for real 0<c<1/64. The outer piece X∈[−1,−a] extends holomorphically in c by the original u integral. The inner piece has local density
(c−X)^−1/2 [ |X|^−2s A_s(c,X) + B_s(c,X) log|X| ],
where A_s and B_s are holomorphic for |X|≤b and |c|≤1/64. Indeed log w=2 log|X|−log D there; the log coefficient of H₁ starts in order w, and that of H₂ starts in order w². For the latter, the order-w log terms cancel in (2+w)H₁+2(1−w)wH₁′: their coefficients are +2w and −2w. Hence dividing by |X|^(2s) leaves no negative-power log.

For every j≥0, first in the common convergence strip −j−1<Re z<−j−1/2, integrate the full line:
I_(j,z)(c)=∫_(−∞)^c(c−X)^−1/2 X^j |X|^z dX
=c^(z+j+1/2) B(z+j+1,1/2)(1−sec πz).
At z=−2s this meromorphic expression vanishes, since the at-most-simple beta pole is multiplied by a double zero. At z=0 it and its z derivative vanish because the beta factor is regular there. Therefore the inner finite-part action on X^j|X|^−2s and on X^j log|X| is minus the analytic tail from X<−a, specialized or differentiated respectively. That tail is
T_(j,z)(c)=(-1)^j Σ_(n≥0) b_n c^n a^(z+j+1/2−n)/(n−z−j−1/2),
where b_n=(-1)^n binomial(2n,n)/4^n, obtained by expanding (c+x)^−1/2 for x≥a. The identity at all needed z follows by meromorphic continuation. This series converges normally for |c|<a even after differentiating in z near zero. Since a/b<1, the Taylor series of A_s and B_s can also be summed normally against these tails. This proves the claimed analytic dependence through the endpoint; no fractional-power remainder has been discarded.

## Uniform bounds and exact negative endpoint interval

For |c|≤1/64 and |X|≤1/4, |e(c)−1|≤2/63, Re D>0.44 and |D|<1.7. Indeed Re(1+X)^2≥9/16 and |X²|≤1/16; multiply the remaining upper perturbation by |1+X|²≤25/16. Thus |w|<.15 and the analytic branch has |log D|<3. The prefactor (π/8)(1+X)^2/[(1+c)^(5/2)√D] has modulus <2. The convergent H₁ and wH₁′ Gauss series, using q_n≤2(n+1), |d_n|<2, give raw analytic part <5 and coefficient of log|X| <1 for both H_s: before dividing by π, one may bound the analytic Gauss sums by 4+12·.15/.85 for H₁ and 10·.15/.85² for wH₁′, and the absolute log coefficients by 4·.15/.85 and 4·.15/.85², respectively. The H₂ bounds follow from its exact contiguous formula. Consequently |A_s|<10 and |B_s|≤512, the latter by the maximum modulus principle after dividing the holomorphic log coefficient by X^(2s) on |X|=1/4.

On the same c disk, |c|/a≤1/8, the tail value at z=−2s has bound 2a^(j+1/2−2s)/(1−|c|/a), because the denominator in each summand is an integer plus 1/2. Its derivative at z=0 has bound (2|log a|+4)a^(j+1/2)/(1−|c|/a). Applying the Cauchy coefficient bounds at b=1/4 and summing the geometric a/b series, the inner J is bounded by
(4·10 a^(1/2−2s)+2·512(2|log a|+4)a^1/2)/(1−|c|/a) < 10^5.
For the outer X∈[−1,−a], Re(c−X)≥a−1/64 and Re e(c)>0. The original u integral is bounded by (π/2)|X|^(−2s−1). This yields outer J bound <5·10^4, including the prefactor. In particular |F|<10^7 on |c|≤1/64.

At c=0 the existing exact directed boundary interval has upper numerator −375034122519510596790173826 over 2^96 for F(0)/(2√2π). It implies F(0)<−1/100 directly. Cauchy gives |F(c)−F(0)|≤10^7 |c|/(1/64−|c|), which is <1/100 for 0≤c≤2^(−36). Thus the sign is rigorously negative on this explicit interval. The bound is intentionally conservative; its main use is an analyticity theorem and a fixed-coordinate convergent endpoint algorithm.

## Scope of the analytic continuation: it is not the ordinary exterior moment

For c<0 the origin lies outside the triangle, so the ordinary two radial moments exist with no finite part. They are not the analytic extension constructed above. Put ρ=−c>0, X=−ρ v with v≥1 in the inner actual Cartesian integral. Since A₁(0,0)=(π/8)H₁(1)=1/2 and A₂(0,0)=(π/8)H₂(1)=1/3, dominated convergence in this rescaling gives
- ρ^(3/2) J₃(−ρ) → (1/2) B(1/2,3/2)=π/4;
- ρ^(7/2) J₅(−ρ) → (1/3) B(1/2,7/2)=5π/48.

The dominance after extending the growing integration interval by zero uses (v−1)^−1/2 v^(−2s), integrable at both ends; the multiplying A_s are bounded on the local disk. The B_s log terms are subleading since their unscaled inner integral is uniformly bounded: |log x|(x−ρ)^−1/2 integrates uniformly on ρ<x<a by splitting at 2ρ. The outer chart stays uniformly bounded. Consequently ρ^(7/2) F(−ρ) →15π/16>0 for the ordinary exterior moments. Thus the regular continuation from positive c is not the exterior positive-integrand sheet, and must not be identified with a global geometric branch across the degeneracy. This last assertion is only about the ordinary radial moments; it does not extend the interior physical half-power interpretation to c<0.

## Larger analytic disk, useful for directed interpolation

The same proof works on |c|≤1/5 by moving the fixed split to a=1/4 and using the X Taylor radius b=8/25. Instead of asking D to lie in a right half-plane on the complex X disk, factor D=e(c)(1+X)^2(1+q), with q=X²/[e(c)(1+X)^2]. Here |e|≥2/3 and |q|≤(8/25)^2/[(2/3)(17/25)^2]<1/3. Use the analytic logarithm log e+2log(1+X)+log(1+q), which has magnitude <2 by the three absolutely convergent log series (for log e, take log(1−c)−log(1+c)). This gives |w|=|q/(1+q)|<1/2, so the same Gauss series holds in a neighborhood and its log dependence splits analytically as before. The prefactor magnitude is <4 by |D|≥(2/3)(17/25)^2(2/3) and |1+c|≥4/5. Before dividing by π, bounds for analytic H₁ and wH₁′ numerators are 14 and 16, respectively, and for their log|X| coefficients 4 and 8. The contiguous formula then gives A_s<40 and B_s<1600, the second after dividing by X^(2s) on |X|=8/25.

In the Taylor tail summation now |c|/a≤4/5 and a/b=25/32: use 2/(1−|c|/a), (2|log a|+4)/(1−|c|/a), and the same geometric Cauchy coefficient factors. The local J_s upper magnitude is <5·10^5. The outer ordinary integral, where X≤−1/4 and Re(c−X)≥1/20, is <10^4 because Re e(c)>0 for |c|<1, so the same uniform |F|<10^7 holds on the larger disk. Finally the exact boundary upper implies F(0)<−3/100 (use π>3 and √2>7/5). Cauchy now gives F(c)<0 even for 0≤c≤2^(−31) from 10^7 c/(1/5−c)<3/100. The broader analytic disk, rather than this intentionally weak explicit microscopic radius, is the main improvement: it allows endpoint Taylor and contour bounds across the first root scale.
