# Two arithmetic aspect exclusions for fully nonresonant shortest two-pair ties

This supplements the exact global shear and near-orthogonality obstruction. Orient the two shortest representatives k=(x,y), l=(X,Y) so 0<x≤X, with normalized cosine |t|<1/2. Put δ=xY−yX=±1, (h=1−t²), (C=x²+X²−2txX), and let c=Q12/Q11. All statements concern the complete two-pair sum, including both light circle modes, not an isolated pair. The resonant cases are independently covered and are not used through analytic continuation.

## 1. Extreme horizontal aspect

If X≥40, a signed simultaneous S₂/S₃ zero is possible only if
```
5x+8y≤−1,   5X+8Y≤−1,   X⁴<8x⁵ .
```
Thus the outer sector X≥40 and X⁴≥8x⁵ is uniformly protected, without bounding either coordinate.

To prove it use the necessary candidate shear (c_*=-5/8-ε), (ε=x⁴X⁴h²/[9(x⁴+X⁴)C²]>0). The two integer shifted projections obey the exact identities
```
5x+8y =−8xε−8δ(X−t x)/C,
5X+8Y =−8Xε+8δ(x−tX)/C.
```
Since C≥X²/2 and each correction in absolute value is ≤24/X, both integers are nonpositive for X≥40. If X≥2x, we can improve the first estimate to
`|5x+8y|≤(32/9)x⁵/X⁴+20/X.`
This follows from (x⁴+X⁴≥X⁴), C≥X²/2 and X+|t|x≤5X/4. If X≥40 and X⁴≥8x⁵ then X≥2x (trivial for x=1, by powers otherwise), so the estimate is <1 and forces 5x+8y=0. More generally that equality forces (x,y)=(8,−5) by primitivity, and for X≥40 it already satisfies X≥2x. The exact alpha equation then requires δ=−1 and
`9(X−t x)(x⁴+X⁴)C=x⁵X⁴h².`
Using X−t x≥3X/4 and C≥X²/2 yields (X³≤(8/27)x⁵), which for x=8 implies X<22. Thus 5x+8y=0 is impossible when X≥40. Likewise 5X+8Y=0 forces X=8, impossible here. This proves all three necessary conditions.

## 2. Near-balanced first coordinates

Write d=X−x>0. For
`x≥2,100,000 and d³≤x²/4`
there is no simultaneous S₂/S₃ zero anywhere on the open seam. This algebraic sector is unbounded in both coordinates. The case d=0 was already excluded by the exact half-integer shear argument.

Let (B_+=x+X), (z=2xX/(x²+X²)), and (q=(Y-y)/d). Exact formulas give
```
c=q−δ B_+(1−t)/(d C),
ε(z,t)= z⁴(1−t²)²/[144(1−z²/2)(1−zt)²].
```
At a possible simultaneous root, the previous note supplies (|t|<7/(dB_+)). At t=0 the derivative in z of ε(z,0) is ≤1/12 on [0,1] (differentiate z⁴/(1−z²/2)); on |t|≤1/2 the absolute t derivative is ≤1/3, using (1-zt≥1/2) and (z⁴/(1-z²/2)≤2). As ε(1,0)=1/72, this shows
```
|c+23/36| ≤ d²/(24x²)+|t|/3,
|q+23/36| < d²/(24x²)+25/(6xd).
```
The second inequality uses (|q-c|≤3B_+/(d(x²+X²))≤3/(xd)) and B_+≥2x. If q≠−23/36, rational spacing forces (|q+23/36|≥1/(36d)). But (d³≤x²/4) and already x≥300 make the displayed upper bound smaller: after multiplying by d it is at most (1/96+1/72<1/36). Thus q=−23/36. The vector l−k is primitive, so this forces d=36 and Y−y=−23. It remains to exclude this exact arithmetic difference direction; no numerical root inference is used.

On that remaining fan, (|t|<7/[36(x+X)]<1/100) and (z≥99/100). The exact compact F formula in the previous note shows that its δ-linear bracket after division by (P²h), (P=xX), is strictly larger than 2. Indeed it is at least
```
4−26/100 − (4/3)/(99/100) − (26/4)(1/100)(101/100)/(99/100) > 2 .
```
Here for the first subtracted alpha term use the actual candidate alpha (alpha=-8ε), giving (|alpha|3SC/(P²h)≤(4/3)/(1-|t|)); for the second use (|alpha|<1/4). The remaining two signed terms in F have common sign −sign(tE), (E=x²−X²=-dB_+), and combined magnitude less than (7 P² h, |tdB_+|), since ((13/8)(3−2α−α²)+104h/C²<7). Thus any solution would have sign(t)=−δ and (|t|>2/(7dB_+)).

If δ=+1, then t<0 and ε(z,t)<1/72, implying c>−23/36. But the exact formula for c on the forced fan gives c<q=−23/36. If δ=−1, then t>0 and c>q. Here for z≥99/100 and 0≤t≤1/100 we have (partial_tε>1/100): differentiate the logarithm of ε to get (2z/(1−zt)-4t/(1−t²)), and use (ε≥(99/100)^4(1-10^{-4})²/144). Consequently
```
ε(z,t)−1/72 > t/100−(1−z)/12
            ≥ t/100−d²/(24x²)
            > 1/(1050 d x)−d²/(24x²) > 0
```
because (B_+≤3x) and (x≥2,100,000>(1050/24)36³=2,041,200). Thus c<q, again a contradiction. This completes the stated near-balanced exclusion.

The precise two additional broad sectors above do **not** yet exhaust integer first-coordinate pairs. The unresolved subset still has the exact narrow negative shear, near-orthogonality bound, and at most one candidate integer representative per first-coordinate pair and determinant branch. Neither a simultaneous interior zero nor an actual initial-action gap is asserted.

## Exact rational constant checks

```python
from fractions import Fraction as Q
assert Q(32,9)/8+Q(20,40)<1
assert 22**3>Q(8,27)*8**5
assert Q(1,96)+Q(1,72)<Q(1,36)
assert Q(4)-Q(26,100)-Q(4,3)/Q(99,100)-Q(26,4)*Q(1,100)*Q(101,100)/Q(99,100)>2
epsmin=Q(99,100)**4*(1-Q(1,10000))**2/144
logdermin=2*Q(99,100)-Q(4,100)/(1-Q(1,10000))
assert epsmin*logdermin>Q(1,100)
assert 2100000>Q(1050,24)*36**3
```

## Sharp limitation of a real-variable sign proof without integer labels

A real determinant-substituted algebraic extension of the exact coefficient formulas **does** have simultaneous zeros. For any real (0<x<X) with (D=X²−x²≥200), fix δ=+1 and set c=c_*(t) to impose R=0 exactly, then set (y=xc_*(t)−(X−tx)/C), (Y=(1+Xy)/x). At t=0 the compact leading coefficient F on this curve is positive by the previous note. At t=−2/D, which lies in [−1/100,0), the two terms not linear in δ have negative sign and total magnitude at least ((39/4)P²h), since tE=2. Meanwhile the δ-linear bracket divided by (P²h) has magnitude less than 6: the first term is bounded by (4+26/100), the alpha terms together by ((4/3)/(99/100)+(26/4)(1/100)(101/100)/(99/100)). By continuity F has a zero in (−2/D,0) where R=0, hence algebraically G=0 as well. This real extension does not set integer momentum labels, so it is not a physical exact phase calculation at those noninteger values. It establishes an obstruction to proving a global sign/nonzero result over continuous real basis coordinates alone and indicates why the remaining proof has to use arithmetic, not simply polynomial positivity on the real determinant-one locus.
