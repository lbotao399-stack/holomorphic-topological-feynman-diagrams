# Exact angular threshold profile in slope coordinates

For true right-isosceles sources r∈[.418,.52], the only remaining finite angular chamber from previous exclusions has apex projected extreme, toward-axis tip median and away-axis tip far, 3<|λ|<360. Put projected positions (0,s g,g), g=l_F, s=l_M/g. **New strict no-go: every s≤.39 in this chamber is negative.** Throughout .39<s<.595, apex score S0 is strictly positive and the combined two-tip contribution is strictly negative. Hence the sign is exactly determined by a positive angular critical profile K_crit compared to the actual radial-only β factor k. The change to slope coordinates (σ,b) has no folds in the chamber, so any first angular stationary zero has ∂_σK_crit=∂_bK_crit=0, not an accidental vanishing of both positive and negative parts. These are structural exclusions and coordinate identities, no numerical angular nodes, root uniqueness, or full-Haar conclusion.

## Slope coordinates and exact beta-free profile

Use exact angular chamber [the exact angular chamber](K5_RIGHT_FINITE_CRITICAL_CHAMBER.md). Let x=p/u, u=sqrt(1−p²), t=T z, z=|tanh h0|, T=tanh R, d=sqrt(1−z²). Let a_M,a_F be projected slopes, b=a_F=tanh g>0 and σ=a_M/a_F. Then
    σ = x(√(1+x²)+t x)/(√(1+x²)−t),
    t = (σ−x)√(1+x²)/(σ+x²),
    A=1+tp = σ(1+x)/(σ+x²),
    B=1−tu = x(1+x)/(σ+x²),
    b=T d/[(√(1+x²)) A].
In chamber g<.5 and .3005<s<.595 by earlier certificate, so s≤σ≤(25/23)s<.65; also t>.59, z>.83, x<.374, √(1+x²)<1.069. For fixed x the first σ expression increases strictly in t; for fixed σ the second t expression strictly decreases in x. Its log derivative satisfies −t′/t ≥1/σ−x. Writing α=A′/A=1/(1+x)−2x/(σ+x²)≤1,
    ∂_x log b at fixed σ = [z²/(1−z²)](−t′/t)−x/(1+x²)−α >1,
by the above rational chamber ranges. Thus (p,z)→(σ,b) is injective analytic with nonvanishing Jacobian; no branch folding within its image. If desired exact inverse uses unique x in branch from this equation then recovers t,p,z. Also
    b²=[T²(σ+x²)^2−(σ−x)^2(1+x²)]/[σ²(1+x)^2(1+x²)]
is rational in x, σ, T. R and k are fixed in angular differentiation. Projection l_F=atanh b and l_M=atanh(σb).

Using Lorentz X0′ and slopes, tip geometric factors from D(p) and D(−u) are
    a_F^geom = sqrt(A)(1−b²)^(1/4),
    a_M^geom = sqrt(B)(1−σ² b²)^(1/4),
so actual normalized tip weights are k a_F^geom, k a_M^geom. Their geometric ratio satisfies
    a_F^geom/a_M^geom ≤sqrt(σ/x)≤sqrt((1+.82x)/.18).
The last bound follows from σ/x formula and √(1+x²)≥1, t≤.82.

## Sign no-go up to s=.39

When s≤.39, σ≤(25/23)·.39<.424. Extend each fixed-σ branch down to t=.59 (unique x since t(0)=1,t(σ)=0 and derivative negative). For the entire t≥.59 branch, x≤σ(1−t/√(1+x²)): first √(1+x²)<1.2 gives x<.216, then √(1+x²)<1.024 sharpens x<.18. Moreover α>0 along this branch, equivalent to σ−2x−x²>0; exact identity
    σ−2x−x² = x(1+x)(2t−√(1+x²))/(√(1+x²)−t).
Thus A(x) is increasing in x, hence largest at t=.59, where A=1+.59p<1+.59·.18. Since k<.969, actual normalized far weight W_F≤k sqrt A<1.02. Median weight W_M>.4 and far score S_F≥0 for s≤.39 (X_F≥3Y_F/2), while S_M negative. Signed sum is at most S0+1.02 S_F+.4 S_M. Its coefficients of g² and g⁴ are
    P2=(−.38+1.58s−1.62s²)/2,
    P4=−(465s⁴−907s³+1635s²−1186s+248)/2400.
Both increase up to s=.39: P2′ positive; P4′(.39)>0 and P4″ globally negative by the negative discriminant of denominator polynomial 930s²−907s+545 (P4″ is its negative /400). Let R=(3/2)^6/700 be the sixth-order cosh remainder coefficient (same as [the checked normalized-gap exclusions](K5_RIGHT_FINITE_CRITICAL_CHAMBER.md)). In units g² upper is P2(.39)+y P4(.39)+(121/50)R y², convex in y=g²∈[0,1/4]. At y=0 negative and y=1/4 <−.0017, so entire s≤.39 negative. This excludes the lower region with no sample points.

## Fixed sign of both competing pieces in remaining chamber

For s≥.39, S0 is increasing with s at fixed g<.5: first derivative contains a positive X term and g[(3/2)sinh(3Y/2)−cosh X sinh Y]≥0 since cosh X<9/4 and sinh(3Y/2)≥(3/2)sinh Y. At s=.39 its normalized quadratic coefficient exceeds .008, its quartic positive, and the negative sixth-order remainder at most R/16<.002. Hence S0>0 throughout.

For s∈[.39,.595], the median normalized score is ≤q_M+R/16 with q_M=(s²−s−1)/2 and its quartic coefficient strictly negative there. Thus −S_M/g² >.6179. The far normalized score upper is q_F(s)+(1/25)/4+R/16, q_F=(1−s−s²)/2 decreasing. The far quartic polynomial f4=−(5s⁴+13s³−15s²+4s−2)/48 is <1/25 on [3/8,3/5], certified by exact Bernstein coefficients on [3/8,1/2] and [1/2,3/5] (their maxima are <.038737 and <.037761). If S_F≤0, the two-tip block is immediately negative. Else:
* s≤.42 gives σ<.457 and x≤σ(1−.59/1.069)<.205, so ratio a_F^geom/a_M^geom<2.55. Then 2.55[q_F(.39)+.01+R/16]<.6179.
* s≥.42 gives x<.292 similarly using σ<.65; ratio <2.63, and 2.63[q_F(.42)+.01+R/16]<.6179.
Thus B_mag=−(a_M^geom S_M+a_F^geom S_F)>0 uniformly. Exact sign is sign of K_crit(r,σ,b)−k(r), where K_crit=S0/B_mag>0. In particular any first positive radius within the proven compact chamber must have K_crit=k(r) with both angular derivatives zero, because the previous geometric exclusions keep maximizing locations off boundaries and the prefactor B_mag never vanishes there. The angular objective contains only geometric factors and no β ratio. No monotonic derivative sign of K_crit in b or σ, or global optimization/uniqueness, is claimed.

All decisions above use exact rational inequalities and elementary trigonometric inequalities. Representative strict arithmetic:
```python
from fractions import Fraction as F
from math import comb
s=F(39,100); R=F(3,2)**6/700
p2=(-F(38,100)+F(158,100)*s-F(162,100)*s*s)/2
p4=-(465*s**4-907*s**3+1635*s*s-1186*s+248)/2400
assert 907**2<4*930*545 and 1860*s**3-2721*s*s+3270*s-1186<0
assert p2<0 and p2+p4/4+F(121,50)*R/16<0
assert F(969,1000)**2*(1+F(59,100)*F(18,100))<F(102,100)**2
assert F(424,1000)*(1-F(59,100)/F(1024,1000))<F(18,100)
coeff=[F(2,48),F(-4,48),F(15,48),F(-13,48),F(-5,48)]
for l,h in [(F(3,8),F(1,2)),(F(1,2),F(3,5))]:
 P=[sum(coeff[k]*comb(k,i)*l**(k-i)*(h-l)**i for k in range(i,5)) for i in range(5)]
 assert all(sum(P[i]*F(comb(j,i),comb(4,i)) for i in range(j+1))<F(1,25) for j in range(5))
qf=lambda s:(1-s-s*s)/2
m=(1+s-s*s)/2-R/16
assert F(255,100)*(qf(s)+F(1,100)+R/16)<m
assert F(263,100)*(qf(F(42,100))+F(1,100)+R/16)<m
assert (1+F(82,100)*F(205,1000))/F(18,100)<F(255,100)**2
assert (1+F(82,100)*F(292,1000))/F(18,100)<F(263,100)**2
assert F(83,100)**2/(1-F(83,100)**2)*(F(20,13)-F(374,1000))-F(374,1000)-1>1

S=F(39,100); x=(1+S)/2;y=1-S
assert x*x/2-F(5,8)*y*y>F(8,1000)
assert ((x+y)**4+(x-y)**4)/2-(F(3,2)*y)**4>0
print('PASS geometric coefficient and Kcrit sign guards')
```
