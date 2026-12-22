# Finite angular critical chamber: exact right-family separation of onset from boundaries

For actual right-isosceles K5 sources in [.418,.52], any pointwise positive placement must have **apex as a projected extreme** and the **transversely toward-axis tip as the projected median**. In the remaining finite polar shear 3<|λ|<360, this forces the narrow angular chamber p<.35, u=sqrt(1−p²)>.936, with the explicit separations p>1/30000 and u−p−Tz>1/24000 given below. This is not a sign conclusion within that chamber. It confines any finite positive onset in this radius range to an interior, algebraically specified stationary zero away from shear boundaries, ties and wrong median order. Full radial Haar sign separate. No angular grid or data replay.

## Orientations and elementary weights

Axially shift apex to l0=0 and write z=|tanh h0| for its absolute signed transverse height parameter, d=sqrt(1−z²), T=tanh R, C=cosh R, k=β(R)sqrt(C)/β(H). Choose transverse-sign convention h0≥0 and axial sign toward tips where both are on same projected side; either reversal preserves signs. At apex, tangent directions of the two right legs are orthogonal. If their transverse components are p,q, their axial components have product −pq. Thus apex projected median implies p,q same sign; apex projected extreme implies p,q opposite signs (projection ties already excluded).

In any case W_tip/W0=k D(p)^(1/4), D(p)=(1−T²)(1−z²)+(z+Tp)², as proved in [the exact all-placement exclusion](K5_RIGHT_GLOBAL_POINTWISE_QUOTIENT_NO_GO.md). On [.418,.52] use k>.89, T<.82, W_tip/W0≤sqrt(1+T), W_tip/W0≥k sqrt(1−T).

* Apex median, both tips toward axis (p,q≤0): D(p)≤max(D(0),D(−1))≤1 by convexity in p, so both tips have weight ≤W0. The universal projected-median-largest score lemma proves strict negativity.
* Apex median, both tips away (p,q≥0): D terms lie between 1−T² and (1+T)². Thus tip-to-tip weight ratio ≤[(1+T)/(1−T)]^(1/4)=exp(R/2)≤sqrt(19/6)<2. Apex-to-tip ratios also <2: lower k(1−T²)^(1/4)>.89·.75>1/2 and upper sqrt(1+T)<2. Universal 2:1 score lemma proves strict negative.

## Apex extreme: away-median exclusion by an exact cone of weights

Let p≥0 and −u≤0 be away and toward transverses, p²+u²=1. Their axial components (now both positive) are u and p respectively. Write a=tanh l; explicit slopes
    a_F=T d u/(1+T z p) for away tip, a_M=T d p/(1−T z u) for toward tip.
The away tip is projected median precisely if a_F≤a_M, equivalently u−p≤Tz. In this case
    D(p)−D(−u)=T(p+u)[2z+T(p−u)]≥T(p+u)z(2−T²)≥0,
so actual median weight M is at least other tip weight F. Also tip weights sum above apex weight A, since W_away/W0≥k(1−T²)^(1/4)>.89·.75 and W_toward/W0≥k sqrt(1−T)>.89·.42. The cone M≥F≥0, 0≤A≤M+F is strictly negative on all nonconstant ordered projections: after M=1 its vertices (A,M,F) are (0,1,0),(1,1,0),(0,1,1),(2,1,1), which give strict signed negativity by median alone, the two pair-sum inequalities, and the 2:1 ratio lemma respectively. This uses the known universal lemmas at fixed projected coordinates and convexity in positive marked weights, not a geometry assumption for vertex weights. Consequently positivity requires u−p>Tz and hence median = toward tip.

## Quantified separation

In remaining annulus, z=|λ|/sqrt(4+λ²)>3/sqrt13. Since r≥.418, exact T(.418)^2·9/13>(.59)². Thus u−p>.59. This gives p<.35 because sqrt(1−.35²)−.35<.59, and u>.936. Now l_M=atanh(a_M), l_F=atanh(a_F) with 0<l_M<l_F. Since |a_F|,|a_M|≤T<.82 by true physical axial projection Lipschitz and leg distance R,
    l_M/l_F ≤ (p/u)(1+Tzp)/[(1−Tzu)(1−a_M²)] < 24 p,
    (l_F−l_M)/l_F ≤ [(u−p−Tz)/(u(1−Tzu))]/(1−a_F²) < 19(u−p−Tz).
Both inequalities use atanh derivative ≤1/(1−a_F²), atanh(a_F)≥a_F, and the exact slope difference. The constants follow from (1+.82·.35)/(.936·.18·(1−.82²))<24 and 1/(.936·.18·(1−.82²))<19. Since relative gaps ≤1/1250 are excluded by [the exact relative near-tie exclusion](K5_RIGHT_RELATIVE_NEAR_TIE_EXCLUSION.md), any positive or signed-zero placement in this allowed sector must obey p>1/30000 and u−p−Tz>1/24000.

## Exact interior angular stationarity if onset lies in this radius interval

For fixed radius, use variables p,z, u=sqrt(1−p²), d=sqrt(1−z²), slopes a_i given above, x_i=exp(l_i)=sqrt((1+a_i)/(1−a_i)), x0=1. Normalized W_i=k D_i^(1/4), W0=1, w_i=W_i sqrt(x_i). Then sign has exact quartic carrier P=Σ_(i<j)(x_i−x_j)^2[w_i x_j²+w_j x_i²−w_k(x_i²+x_i x_j+x_j²)] from finite quotient. If a true first positive radius r_* is inside [.418,.52], take a sequence of positive placements approaching its infimum. By central/large shear exclusion and separated p bounds these lie in an explicit compact box, and limit interiority follows from strict exclusion of all its angular boundary pieces (wrong median, p=.35 or p=0, normalized ties/near ties, z=3/sqrt13 and z=360/sqrt(360²+4)). Hence a limiting finite placement is a zero and an angular local maximum, so
    P(r_*,p,z)=0,  ∂_pP(r_*,p,z)=0,  ∂_zP(r_*,p,z)=0.
The exclusions make it impossible for such an onset to occur in the excluded symmetry/tie regions or run off to infinite shear. For an exact candidate solver, differentiate log x_i by (∂a_i)/(1−a_i²), log w_i by (∂D_i)/(4D_i)+(∂a_i)/(2(1−a_i²)), with u_p=−p/u and d_z=−z/d and all denominators positive in chamber. Together with u²=1−p²,d²=1−z²,x_i²(1−a_i)=1+a_i,w_i^4=k^4 D_i x_i² and branch positivity, this is a finite semialgebraic stationarity system at fixed radial k; no CAD/root count has been run. Existence/uniqueness of r_* in this particular interval is conditional and not asserted.
## Exact normalized-gap boundary exclusion for finite right-source chamber

On r∈[.418,.52], prior exact placement analysis restricts any positive/first-onset candidate to the toward-tip median chamber with 3<|λ|<360, p<.35 and u−p>Tz, where u=sqrt(1−p²), z=|tanh h_apex|, T=tanh R. In that chamber write projected positions (0, s g, g) for apex, toward/median, away/far, respectively, where 0<s<1. **The actual signed placement is strictly negative whenever s≤.30 or s≥.63.** Thus a positive placement or angular first-onset stationary zero requires .30<s<.63. Via previous exact geometric gap inequalities s<24p and 1−s<19(u−p−Tz), one also obtains p>1/80 and u−p−Tz>.019, keeping first onset quantitatively away from both tied boundaries. No sign conclusion in the central interval (.30,.63); no angular integration or Haar claim.

## Known geometry gives uniform g and marked-weight bounds

Normalize apex W0=1. In chamber z>3/sqrt13>.83, T<.82 and p<.35. Thus a_F≤T sqrt(1−z²)<.455< tanh(1/2), so g<1/2 (tanh(1/2)>.46 follows e>163/60). Away weight W_F=k D(p)^(1/4), with D(p)=(1−T²)(1−z²)+(z+Tp)² and k bounds from exact prior radial envelopes. Lower W_F≥k sqrt z>.89 sqrt(.83)>.8. Upper W_F≤k sqrt(1+Tp)<.969 sqrt(1+.82·.35)<1.1; k<.969 was proved from concavity comparison of tanh H−tanh R on the compact band. Median weight W_M≥ k sqrt(1−T)>.4 by using k lower .89,.94,.945,.947 on the radial intervals ending .48,.50,.51,.52 respectively. See the preceding exact chamber construction for exact definitions and the underlying no-go.

## Fourth-order cosine certificate

For each marked score S_i use cosh X cosh Y=[cosh(X+Y)+cosh(X−Y)]/2. In units g the triples of arguments (X+Y, X−Y, 3Y/2) can be taken:
    apex:   ((3−s)/2, (3s−1)/2, 3(1−s)/2);
    far:    ((2+s)/2, (2−3s)/2, 3s/2);
    median: ((2s+1)/2,(2s−3)/2, 3/2).
Absolute values ≤3/2. Since g<1/2, cosh expansion through degree four has remainder in [0,(a g)^6/700] for each real argument ag with |ag|≤3/4: geometric tail bound from 6! and successive ratios ≤(3/4)^2/56. For an upper bound on any S_i, omit the subtracted remainder and bound the two positive remainders by Rg^6, R=(3/2)^6/700=729/44800.

**Low gap s≤.30:** S_F≥0 exactly as X_F/g=1−s/2≥3s/2; S_M<0. Hence signed S ≤U_L=S0+1.1 SF+.4 SM. Its g² and g⁴ coefficients P2,P4 are
    P2=(−.3+1.5s−1.7s²)/2,
    P4=−(97s⁴−171s³+315s²−234s+48)/480.
Both increase on [0,.30], using obvious derivative of P2 and bounding numerator of −P4′ by 388(.30)^3+630(.30)−234<0. Thus P2≤−.0015 and P4≤−.004830625. Let y=g²∈[0,1/4]. Upper U_L/g² ≤P2(.30)+y P4(.30)+(5/2)R y² is convex in y, so maximum at endpoints. At y=0 negative; at y=1/4 exact upper −29587/179200000<0.

**High gap s≥.63:** First SF<0: its g² coefficient (1−s−s²)/2 decreases, quartic coefficient −(5s⁴+13s³−15s²+4s−2)/48 decreases for s≥.63 (derivative numerator 20s³+39s²−30s+4 increasing and positive there). At s=.63 the conservative upper of SF/g² using y≤1/4, y²≤1/16 and these coefficient maxima is strictly negative. Thus signed S≤U_H=S0+.8 SF+.4 SM, with coefficients
    Q2=(−.6+1.8s−1.4s²)/2,
    Q4=−(41s⁴−105s³+180s²−123s+27)/240.
Q2≤−3/280 by completing square. Q4 decreases on [.63,1] and Q4(.63)<0: derivative sign follows 164s³−315s²+360s−123 positive at .63 and increasing since its derivative has negative discriminant and positive leading coefficient. Thus U_H/g²≤−3/280+(11/5)R/16<0.

## Exact constants checker (no angle mesh)

```python
from fractions import Fraction as F
lo4=lambda s:-(97*s**4-171*s**3+315*s*s-234*s+48)/480
hi4=lambda s:-(41*s**4-105*s**3+180*s*s-123*s+27)/240
f4=lambda s:-(5*s**4+13*s**3-15*s*s+4*s-2)/48
c=F(3,10);h=F(63,100);R=F(3,2)**6/700
assert 388*c**3+630*c-234<0
assert -F(3,2000)+lo4(c)/4+F(5,2)*R/16 == -F(29587,179200000)
assert 20*h**3+39*h*h-30*h+4>0 and 60*h*h+78*h-30>0
assert (1-h-h*h)/2+f4(h)/4+R/16<0 and f4(h)>0
assert 630**2-4*492*360<0 and 164*h**3-315*h*h+360*h-123>0
assert hi4(h)<0 and -F(3,280)+F(11,5)*R/16<0
for r,k in [(F(12,25),F(89,100)),(F(1,2),F(94,100)),(F(51,100),F(945,1000)),(F(13,25),F(947,1000))]:
 assert k*k*(1-2*r/(1+r*r))>F(4,10)**2
assert F(969,1000)**2*(1+F(82,100)*F(35,100))<F(11,10)**2
assert F(89,100)**2*F(83,100)>F(8,10)**2
assert F(82,100)**2*F(4,13)<F(455,1000)**2
assert 720*(1-F(3,4)**2/56)>700

lo2=lambda s:(-F(3,10)+F(3,2)*s-F(17,10)*s*s)/2
U=lambda s:lo2(s)+lo4(s)/4+F(5,2)*R/16
lc=F(601,2000); hc=F(119,200)
assert 388*lc**3+630*lc-234<0 and lo2(lc)<0
assert U(lc)==-F(5232408676279,215040000000000000)
assert 388*hc**3-513*hc**2+630*hc-234>0 and 1026**2-4*1164*630<0
assert lo2(hc)<0 and U(hc)==-F(5735227759,21504000000000)
assert hi4(hc)<0 and 164*hc**3-315*hc**2+360*hc-123>0
assert lc/24>F(1,80) and (1-hc)/19>F(21,1000)
import sympy as sy
s=sy.symbols('s')
args=[((3-s)/2,(3*s-1)/2,3*(1-s)/2),((2+s)/2,(2-3*s)/2,3*s/2),((2*s+1)/2,(2*s-3)/2,sy.Rational(3,2))]
for w,ff2,ff4 in [(F(11,10),lo2,lo4),(F(4,5),lambda s:(-F(6,10)+F(18,10)*s-F(14,10)*s*s)/2,hi4)]:
 for n,ff in [(2,ff2),(4,ff4)]:
  term=sum(wi*((a**n+b**n)/2-c**n)/sy.factorial(n) for wi,(a,b,c) in zip((1,w,F(2,5)),args))
  assert sy.expand(term-ff(s))==0
print('PASS exact chamber score algebra and .3005/.595 boundary guards')
```

## Slightly tighter exact chamber interval (.3005,.595)

The same coefficient certificate, without new placement tests, gives strict negativity for s≤601/2000=.3005 and s≥119/200=.595. In low case monotonic U_L coefficients still hold to .3005, and convex endpoint normalized upper at g²=1/4 is exactly −5232408676279/215040000000000000; at g²=0 still negative. In high case split on sign of S_F rather than first establishing it negative. When S_F≥0, use U_L; both coefficients decrease for s≥.595, because P2 derivative is negative there and numerator of −P4′, 388s³−513s²+630s−234, is positive at .595 and increasing (its derivative has negative discriminant and positive leading coefficient). Upper normalized certificate is convex in y=g², and its two endpoint values at s=.595 are negative: P2(.595)<0 and P2(.595)+P4(.595)/4+(5/2)R/16=−5735227759/21504000000000. When S_F<0 use U_H; Q4(.595)<0 and its derivative already negative there and thereafter, while Q2≤−3/280 still. Thus it is also strictly negative in this branch. New conditional chamber requirement .3005<s<.595 implies p>1/80 and u−p−Tz>.021 from earlier geometry. This remains a boundary proof only.
