# Global exclusion of rational simultaneous roots in the fully nonresonant open two-pair torus problem

Use the canonical integer basis (x,y),(X,Y), with determinant δ=±1 and 0<x<X. Write P=xX, S=x²+X², D=X²−x², B4=x⁴+X⁴, C(t)=S−2Pt, W(t)=xy+XY−t(xY+Xy), c(t)=W(t)/C(t), and h=1−t². Earlier exact results show that a physical simultaneous second/third coefficient zero obeys 0<|t|<7/D, R=9 B4 C(8W+5C)+8P⁴h²=0, and
\[
F(ε)=3δS E_ε,\qquad
E_ε=(X−εx)[5(X−εx)+8(Y−εy)],\qquad ε=±1.
\]
The normalized F coefficient identities and residual parity facts are recalled below. This note excludes all rational t in that physical range. Together with the separate proven rational-only reduction, it closes the fully nonresonant open two-pair case.

## Endpoint divisibility

Write t=u/v in lowest terms, with v>0. The sharper claim is $v−εu\mid 3E_ε$, for each endpoint sign ε. Fix pⁿ dividing v−εu, so p is prime to v and t≡ε mod pⁿ.

* If p≥5 and p does not divide S, apply F(t)=0 and the displayed endpoint value; this gives pⁿ|E_ε.
* If p≥5 divides S, primitivity of x,X makes P a p-unit, B4≡−2P² is a p-unit, and N=S v−2P u is a p-unit. In the primitive equation (9B4 v²N U_b+8P⁴(v²−u²)^2=0), with (U_b=v(8W(t)+5C(t))), one obtains p^(2n)|U_b. As (U_b≡vE_ε\pmod{p^n}), the same divisibility follows.
* For p=3, S is always a 3-unit (at least one of x,X is a unit mod 3, and squares are 0 or 1). F gives p^(n−1)|E_ε.
* If x,X have mixed parity, F has odd constant term and all nonconstant coefficients even. Homogenizing F implies v is even; then u, v−εu are odd, so no 2 condition is needed. Specifically, with U₀=5S+8(xy+XY), U₁=10P+8(xY+Xy), and A=(x+y)(x+2y)−(X+Y)(X+2Y), the coefficients in descending order are −52P²A, −4P²δ, 52P²A−3δS U₁, δ(3S U₀+4P²).
* If x,X are both odd and 2 divides v−εu, then v,u are both odd. The determinant forces y,Y of opposite parity, so A is odd and both f₃,f₂ have valuation 2. Also f₁/4=13P²A−3δ(S/2)(U₁/2) is even since both terms are odd (S/2 and U₁/2=5P+4W₁ are odd). Consequently F′(ε) has valuation exactly 2, the Taylor coefficients of degrees two and three are multiples of 4, and for n≥1 the Taylor difference F(t)−F(ε) has valuation n+2. Since ord₂(3δS)=1, ord₂(E_ε)=n+1. If 2 does not divide the endpoint denominator difference there is nothing to check. No earlier parity theorem is needed.

Multiplying the prime power implications proves the claim.

## Archimedean contradiction

If E₊=0 then the positive horizontal coordinate of the primitive difference (X−x,Y−y) satisfying 5(X−x)+8(Y−y)=0 is precisely 8, and Y−y=−5. Primitivity follows from det((x,y),(X−x,Y−y))=δ. For x<1000 the exact small-coordinate scan applies because X<1008. For x≥1000, putting X=x+8 gives X≤2x, P/S≥2/5, and D/S≤8/x. Use |t|<1/2, h≥3/4, C≤2S and B4≤S² to obtain from R=0 that |8c+5|≥(8/36)(2/5)^4(3/4)^2=2/625. In contrast E₊=0 and the exact Möbius identity below imply |8c+5|=D|1−t|/(8C)≤3D/(8S)≤3/x≤3/1000<2/625.

Otherwise the sharper divisibility gives v−u≤3|E₊|; the weaker estimate v−u≤6|E₊| already suffices. The Möbius difference is exact:
\[
E_+=(8c(t)+5)(X−x)^2+8δ D(1−t)/C(t),
\]
because 2P(xy+XY)−S(xY+Xy)=δD. Since (8c(t)+5=-8P^4h^2/(9B4 C(t)^2)), (B4≥S²/2), and (C(t)≥S(1−7/D)), put (r=(X−x)/(X+x)) and use (P/S=(1-r²)/(2(1+r²))) to conclude
\[
\frac{|8c(t)+5|(X−x)^2}{D}
\le \frac{r((1-r²)/(1+r²))^4}{9(1−7/D)^2}
< \frac{1}{54(1−7/D)^2}.
\]
Here log((1−r²)/(1+r²))≤−2r² (integrate 2/(1−s²)≥2), and the maximum of r exp(−8r²) is 1/(4√e)<1/6. For the other term use D/S<1 and |t|<7/D. Therefore
\[
6|E_+|<\frac{D}{9(1-7/D)^2}+\frac{48(1+7/D)}{1-7/D}
<\frac{9D}{80}+49< D/7-1\qquad(D≥2000).
\]
But v>|u|D/7 gives v−u≥v−|u|>|u|(D/7−1)≥D/7−1. Contradiction. If D<2000 then D≥2X−1 implies X≤1000, protected by the already replayed exact scan. This closes even the formerly unrestricted numerator classes.

Exact scalar checks:
```python
from fractions import Fraction as Q
assert 1/(9*(1-Q(7,2000))**2)<Q(9,80)
assert 48*(1+Q(7,2000))/(1-Q(7,2000))<49
assert 2000*(Q(1,7)-Q(9,80))>50
assert Q(5,2)>Q(9,4) # e>1+1+1/2> (3/2)^2
assert Q(8,36)*Q(2,5)**4*Q(3,4)**2 == Q(2,625)>Q(3,1000)
```
Dependencies: physical critical shear and near-orthogonality at common zero, bounded small-coordinate scan, and separate rational-only theorem (the latter is needed only to extend this rational theorem to all physical simultaneous zeros). No assumption on frequency arithmetic beyond the fixed graph's two exactly computed relative coefficients.

## Exact endpoint regression replay (Node.js)

This symbolic-input arithmetic regression is not the proof and does not enumerate rational witnesses. It checks both determinant signs over small exact fixtures, verifies the full Möbius sign formula, tests the zero-endpoint vector and both parity cases, and finds a local mod-13⁴ quartic lift on the p|S branch with the expected extra p-divisor of U. Save as a CJS file and run with Node.js.

Standalone [exact Node.js replay](verify_endpoint_divisibility.cjs).
