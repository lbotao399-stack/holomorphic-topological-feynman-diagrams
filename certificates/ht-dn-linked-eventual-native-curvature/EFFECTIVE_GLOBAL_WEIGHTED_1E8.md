# Positive fixed-source unimodality for λ at least 10^8

For the actual linked positive fixed-source boundary response, there is exactly one simple global maximum for every λ=2b≥10^8. The physical slope has strict signs on the two open sides of the maximum. This is an explicit sufficient eventual threshold, not a claim of an optimal onset or of the missing finite corridor above 40. It is not a conclusion about arbitrary positive mode mixtures or the full signed carrier.

Use the notation and exact positive native mode representation of the [previous eventual certificate](EFFECTIVE_GLOBAL_WEIGHTED_1E9.md) and the [moving-left guard](EFFECTIVE_GLOBAL_WEIGHTED_1E14.md). In particular 0<X<1, u=1−X, q_j=u^j g_j, the native generating sum is q=Σ q_j λ^(2j)/(2j)!, and t=λ√u in the right estimates. The positive Gamma-Laplace amplitude A_j(X) in the pair coefficient law below is the residual factor after the consecutive binomial and mode factors have been removed. The separately normalized right-edge A_j used in the endpoint derivative bound is g_j(X)/g_j(1). The two normalizations are not interchanged. Write D_X=X∂_X and use the same native log-curvature gate C, so C/q² has its sign.

## Hypergeometric comparison with a two-step outward shift

Fix total pair mode n=j+k≥4 and 0<X<1. After common factors are removed, the positive conditional law in the s=λ² coefficient of C is
  p_n(j) ∝ h_n(j) A_j(X) A_(n-j)(X),
  h_n(j)=binom(n+2,j) binom(n+2,n-j).
It is exactly symmetric about c=n/2. The established Gamma-Laplace mode ratio gives
 (m+.5)/(m+2.5) ≤ A_(m+1)/A_m ≤ (m+2.5)/(m+.5)
for every m and X. On the outward side j≥ceil(c), k=n−j≥1, this implies
  p_n(j+1)/p_n(j) ≤ k(k+2)/[(j+1)(j+3)] × (j+2.5)/(j+.5) × (k+1.5)/(k−.5)
  ≤ (k+2)(k+4)/[(j−1)(j+1)] = h_n(j−1)/h_n(j−2).
The second inequality is exact: k(k+1.5)≤(k−.5)(k+4) iff k≥1; (j+2.5)(j−1)≤(j+.5)(j+3) for j≥2.

Consequently |J−c| under p_n is stochastically dominated by the shifted base weighting q(d)∝m(d) h_n(c+d−2) for d≥d_min, with m(d)=2 except m(0)=1 and d_min=0 or 1/2 according to parity. This is a direct monotone likelihood-ratio comparison on the available outward points (the multiplicity ratio cancels). To bound its second moment, discard the lowest exceptional multiplicity point if needed, then restrict Y=Z−c further to Y≥0 and restore the omitted top of the base support; each operation increases the law of d=Y+2. For the symmetric base hypergeometric Z, conditioning Y≥0 gives E[Y²|Y≥0]≤σ_n² and E[Y|Y≥0]≤σ_n, where exact σ_n²=n(n+4)/[4(2n+3)]<n/8+5/16. Therefore the actual coefficient law satisfies
 E_p[(J−c)^2] ≤ (σ_n+2)^2,
 E_p[(j−k)^2] ≤4(σ_n+2)^2.
Unlike a crude multiplicative amplitude comparison, this retains the sharp leading n/8 variance uniformly in X. No continuum/Poisson limit or mode-dominance assumption was used.

## Right-half grouped curvature and bounded join

**Grouped normalization and small n.** Let w_j=q_j/(2j)! and M_n=[s^n]q²>0, s=λ². Exact symmetrization yields [s^n]C/M_n=E_n[(c_j+c_k)/2+(X/2)(u(P_j−P_k))²], c_j=−2+u²(P_j+X P'_j). Since u²D_X² log(Xρ_j)=X c_j=−(j+2)X+u²D_X² log g_j, the proved upper 19 gives c_j≤−j+19/X (drop the favorable −2). For n=0,1,2,3 the conditional pair square is trivially ≤n²≤9<16≤4(σ_n+2)², so the coalesced estimator does not omit small n. For n≥4 the outward likelihood calculation is valid for all integer j≥ceil(n/2), k≥1; denominators j−1,k−1/2 positive. The comparator's support may start at Y=−2 and end below the upper base endpoint. First condition on Y≥0 (removing any half-multiplicity d=0 simultaneously), then restore the excluded high end. Both moves increase the expectation of (Y+2)². Symmetry gives E[Y²|Y≥0]≤σ_n², including even n with a central atom; odd n has no atom. This verifies the two-step estimator rather than appealing to variance monotonicity.

**Absolute posterior first moment.** The true modal posterior at fixed X is exactly the q_j/(2j)! source weights normalized, where the common u² factor in ρ_j cancels. Its birth ratio comparison with Bessel β=14 and half an even-conditioned Poisson yields t/2−29/4≤E[j]≤t/2 for every t>0. This uses monotone likelihood ordering of the mean only; the lower reference has r=t(1−s) a decreasing tilt of Gamma(29/2), so E[r]≤29/2 and mean=(t−E[r])/2. The upper reference mean is t tanh t/2≤t/2. Under squared q weights n=j+k has μ_n=2E[j], so t−29/2≤μ_n≤t, not an asymptotic comparison.

**Grouped sum and weighted derivative.** On the actual positive posterior the weighted residual range is ≤9; thus u(P_j−P_k)=−(j−k)+(S_j−S_k)/X and triangle inequality in L² gives ≤2(σ_n+2)+9/X. Use σ_n²≤n/8+5/16 and Jensen only on the concave square root after summing positive weights. Expanding gives
 C/q² ≤−(2−X)μ_n/4+19/X+(5/8)X+(4X+9)^2/(2X)+(4X+9)√(μ_n/2+5/4).
For 1/2≤X<1 the middle rational function 19/X+(4X+9)^2/(2X)=59.5/X+36+8X is convex and ≤159. The mean offset costs ≤87/16 and (5/8)X≤5/8, total constants <166. Therefore upper bound −t/4+166+13√(t/2+5/4) is strictly decreasing t≥2600 and already negative at 2600 (√1301.25<37 gives <−3). No omitted part has been presumed negative.

**Bounded join at exact t=2600.** On y=t²≤Y=2600² use real endpoint derivatives a=1100,b=24000 on κ≥.9; λ≥2.5·10^7 forces u≤Y/λ²<10^-7, so the derivative strip is certainly valid. Required λ²≥32·1100·2600³=618675200000000 <625000000000000. The covariance comparison makes bounded curvature strictly negative, so the two exact t=2600 sides overlap. Positive q and q(1) give strict V edge, not a boundary atom. The already audited λ≥10^8 left segment and moving-left guard extend this to all X.

## Bounded left: enlargement of the relative disks

## Geometry and complex native estimate

Fix real center x0∈[0,36], d=(1+2x0)/4 and |z−x0|≤d. Then |z|≤217/4=54.25<55, |1+2z|≥(1+2x0)/2≥1/2 and x0/d≤2. Let L=λ/2≥5·10^7; good j∈[7L/8,9L/8] gives w=jz/L with |w|≤(9/8)(217/4)<62, B=1+|w|≤63, and j≥43,750,000>6600². Let κ=w/(2j−w), β=|κ|≤(51/100)|w|/j since |w|/j<2/51. No assertion of positive polynomial coefficients at complex z is used.

Under the actual normalized L_m(0) law, s_L=2√(A B_gamma) with Gamma shapes j+(m+1)/2 and m/2. For η=1/[10(j+1)], Young gives 2βs_L≤ηA+4β² B_gamma/η. The second argument ≤80·62²/j<1/125 and its log-mgf cost ≤2/124<1/8. The first cost ≤(j+5/2)η/(1−η)<1/8. Thus E exp(2βs_L)<e^(1/4)<2, genuine complex domination, and E s_L²≤9j. By Cauchy–Schwarz,
 |L_m(κ)/L_m(0)−1|≤5β√j≤(51/20)|w|/√j <1/40.
The last strict inequality follows from (51/20)·62/6600 <1/40.

Write s=|w|. Exact a_r polynomial bounds used are |a0−(1+2w)|≤40B²/j, |a1−(2+2w)|≤20B²/j and |a2|≤10B. For a1, (2N+1)κ−2w=(7+2w)w/(2j−w); adding the κ² and endpoint prefactor costs ≤(9+20s)s/j≤20B²/j. Divide by |1+2z|≥1/2, not 1+2w. The identity |(1+2w)/(1+2z)|≤1+3/8 gives |a0|/|1+2z|<7/5 and |a1|/|1+2z|<17/5 (the coefficient errors at j≥6600² are more than small enough). Also 80B/√j≤80·63/6600<77/100. Thus normalized L4 cost is ≤[(77/100) B+(357/100)s]/√j and L3 cost ≤(17/5)·2·(41/40)/√j=6.97/√j. L2 cost ≤41B/j≤1/√j. Origin normalization 1+2L3(0)/L4(0) adds ≤(11/8)·4/√j=5.5/√j. The outer factor (1+κ)^2 exp[(j+2)log(1−w/j)+w] has modulus ≤101/100 and deviation ≤12 B²/j by the analytic log remainder and tiny β. Applied to 1+2w, the deviation costs ≤(11/8)·12 B²/j≤10/√j because (33/2)·63²/6600<10. Consequently
 |ρ_j(w/j)/ρ_j(0)−e^-w(1+2w)|/(|1+2z| |e^-w|)
 ≤[(22/5)s+25]/√j:
the s coefficient is at most 1.01(.77+3.57)=4.3834<4.4, constant ≤1.01(.77+6.97+1+5.5)+10<25.

## Conditional mass and tilt bounds

For even-conditioned N=2j ~ Pois(2L), bad is outside [7L/8,9L/8] in j. Chernoff shifts ±1/16, with e^(±h)−1≤±h+h², give per-tail unconditioned exponent −λ/256, hence conditioned union ≤4 e^(−L/128). Exact consecutive native-origin ratio makes max/min on good ≤((9L/8+3/2)/(7L/8+1/2))²<17/10; ν(good)>17/20, so π/ν<2 there. The exact even-Poisson centered bound Eν[(j−L)²]≤L gives sqrt(E_good δ²)≤sqrt(2/L)≤1/5000, δ=1−j/L.

For |r|≤220 the exact cosh mgf Eν exp(rδ)=e^r cosh(λ exp(−r/λ))/cosh λ is <2: the residual exponent ≤r²/λ≤.000484, and the even-cosh correction is exponentially tiny (already <1.001). Thus E_good exp(4 Re(z)δ)≤4 and the straight-line exponential bound gives
 E_good exp(2 Re(z)δ) ≤1+ (110/5000)√5 <1+99/2000<21/20.
Consequently E_good exp(Re(z)δ)<41/40, and E_good[|δ|max(1,e^(Re(z)δ))]≤(1/5000)√(41/20)<(179/125)/5000.

The good complex native error is ≤[(22/5)·62+25]·(41/40)/6600=.046249…<.04626. The exact ratio φ(w)/φ(z)=exp(zδ)[1−2zδ/(1+2z)] and |2z/(1+2z)|≤3 give scale shift ≤58·(179/125)/5000=.0166112<.01662. For bad indices, the positive ambient Bernstein bound and Poisson square moment give relative bad density ≤14400 L^(5/2) exp(9·55+6−L/256) (new Chernoff square root); splitting exp(−L/256) equally and applying the cubic Taylor lower bound to exp(L/512) gives prefactor ≤14400·6·512³/√L and remaining exponent below −100. Thus <10^-10. Separately bad π mass ≤38400 L^(3/2)e^(−L/128)<10^-10 by the same split and a quadratic Taylor bound. Combining all, the error is <.04626+.01662+2·10^-10<63/1000.

## Cauchy and signs, with exact margins

At each real center x=x0, Cauchy on E=rλ/φ−1 with x/d≤2 and |E|<63/1000 gives x|E′|≤126/1000, x²|E″|≤504/1000. Hence weighted log-slope error <126/937<135/1000 and weighted log-curvature error
 ≤630/937+(126/937)² <7/10
(the last follows from 10(630·937+126²)=6061860<7·937²=6145783). No tiny φ denominator after the relative transformation. These are below the respective sign margins 2/3 on z≤1 and 7/9 on 1≤z≤36. At z=36, X≤1/2, tX≥72/√2>50 and t≥10000, so the separately audited moving-left guard applies. This joins the moving-left bound without inferring any sign in a finite source corridor.

## Transfer to the physical smoothed profile

The native integrating-factor and endpoint checks are those used in the [previous certificate](EFFECTIVE_GLOBAL_WEIGHTED_1E9.md). For the smoothing step see also the [strict TP3 audit](../ht-dn-linked-native-source-ten-to-twelve/TP3-audit.md).

**Actual strict confluent TP3.** For log-Gamma translation k_α(t−y), the positive weights factor out of exp(a b) with a=e^t increasing and b=−e^(−y) increasing. For the reflected k_α(y−t), use a=−e^(−t) increasing and b=e^y increasing, so repeated t rows have the same strict ECT argument without relying on an unstated transposition property. The change from a derivative to t derivative and positive row factors is triangular with positive diagonal for successive confluent evaluation rows. Continuous Cauchy–Binet combines the three log-Gamma kernels in log(E/T); differentiation/Fubini is justified by bounded integrable Gamma derivatives (polynomial in exp r times the density) and absolute expanded determinant integrals. Strict positive minors integrate to strict positive minors on ordered intermediate nodes.

The native Δ>0 survives convolution exactly because ∫K=1. For 0<c<max native Q the signed function S_c=m−c(Δ+F) has exactly two simple switches and is bounded (not integrable by itself, but convolution with each K derivative is). If the physical ratio had three zero conditions at that level (counting value/derivative/second derivatives when applicable), form the exact determinant combining those observation rows and columns at the two native switches and the integrating variable. Strict confluent TP3 forces its alternating signs, so its product with S_c has strict constant sign and integral cannot vanish; expansion by one column forces vanishing, contradiction. Physical ratio is strictly below max Q by its positive weighted-average form and has zero limits at both p endpoints, so a positive interior maximum exists. A degenerate maximum or two distinct maxima give ≥3 conditions. A submaximal stationary point gives multiplicity≥2 and another level crossing by the zero tails and higher maximum, also impossible. Thus strict slopes everywhere on the respective open sides of the unique nondegenerate maximum; do not claim the derivative limit at p=0 or ∞ is nonzero. No part of this proves the full signed carrier or the finite compact-to-eventual gap.
