# Exact normalized-gap boundary exclusion for finite right-source chamber

On r∈[.418,.52], prior exact placement analysis restricts any positive/first-onset candidate to the toward-tip median chamber with 3<|λ|<360, p<.35 and u−p>Tz, where u=sqrt(1−p²), z=|tanh h_apex|, T=tanh R. In that chamber write projected positions (0, s g, g) for apex, toward/median, away/far, respectively, where 0<s<1. **The actual signed placement is strictly negative whenever s≤.30 or s≥.63.** Thus a positive placement or angular first-onset stationary zero requires .30<s<.63. Via previous exact geometric gap inequalities s<24p and 1−s<19(u−p−Tz), one also obtains p>1/80 and u−p−Tz>.019, keeping first onset quantitatively away from both tied boundaries. No sign conclusion in the central interval (.30,.63); no angular integration or Haar claim.

## Known geometry gives uniform g and marked-weight bounds

Normalize apex W0=1. In chamber z>3/sqrt13>.83, T<.82 and p<.35. Thus a_F≤T sqrt(1−z²)<.455< tanh(1/2), so g<1/2 (tanh(1/2)>.46 follows e>163/60). Away weight W_F=k D(p)^(1/4), with D(p)=(1−T²)(1−z²)+(z+Tp)² and k bounds from exact prior radial envelopes. Lower W_F≥k sqrt z>.89 sqrt(.83)>.8. Upper W_F≤k sqrt(1+Tp)<.969 sqrt(1+.82·.35)<1.1; k<.969 was proved from concavity comparison of tanh H−tanh R on the compact band. Median weight W_M≥ k sqrt(1−T)>.4 by using k lower .89,.94,.945,.947 on the radial intervals ending .48,.50,.51,.52 respectively. See 03-ordered-chamber.md for exact definitions and the underlying no-go.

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
```

## Slightly tighter exact chamber interval (.3005,.595)

The same coefficient certificate, without new placement tests, gives strict negativity for s≤601/2000=.3005 and s≥119/200=.595. In low case monotonic U_L coefficients still hold to .3005, and convex endpoint normalized upper at g²=1/4 is exactly −5232408676279/215040000000000000; at g²=0 still negative. In high case split on sign of S_F rather than first establishing it negative. When S_F≥0, use U_L; both coefficients decrease for s≥.595, because P2 derivative is negative there and numerator of −P4′, 388s³−513s²+630s−234, is positive at .595 and increasing (its derivative has negative discriminant and positive leading coefficient). Upper normalized certificate is convex in y=g², and its two endpoint values at s=.595 are negative: P2(.595)<0 and P2(.595)+P4(.595)/4+(5/2)R/16=−5735227759/21504000000000. When S_F<0 use U_H; Q4(.595)<0 and its derivative already negative there and thereafter, while Q2≤−3/280 still. Thus it is also strictly negative in this branch. New conditional chamber requirement .3005<s<.595 implies p>1/80 and u−p−Tz>.021 from earlier geometry. This remains a boundary proof only.
