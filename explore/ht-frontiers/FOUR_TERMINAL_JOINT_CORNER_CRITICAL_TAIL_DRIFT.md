# Exact matched critical equality: physical far-left tail sign and shifted threshold
Let ε=η−1/6→0+, r=r_ε the exact born limiting root, a=η+1/2, L_c=4 exp(γ−2). At exact matched critical equality δ=L_c r the actual negative-infinity phase tail is strictly positive for each sufficiently small ε. The actual physical D(0)=0 threshold in δ/(L_c r)∈[1/2,2] is unique and lies slightly below nominal:
log[δ_c/(L_c r)] = [1/54−L_c/24+o(1)] r/ε².
This controls the far-left tail only: no claim about how many finite real roots exist, or that no intervening large negative roots occur at exact equality.

## Exponentially small refinement of limiting root relation
In the exact limiting two-moment equation m1=−m0 A/(2B), define ℒ=log(1/(ar))+log4−2−γ and g=η(1−2η)/a. The m1 residual is m1=ℒ+O(r log(1/r)). For m0 the sharper uniform estimate is m0=2/a−r log(1/r)+O(r): its defining density at infinity is u^−2+O(u^−3), so subtract the model tail u^−2 for u≥1, whose Laplace decrement is −r log(1/r)+O(r), and bound the remainder by its integrable first moment. Write A=A0+A1r+O(r²), B=B0+B1r+O(r²), A0=−6η(1−2η), B0=6ε, B1=1−12η. The ratio T=−A/(2B) has T0=η(1−2η)/(2ε)∼1/(18ε) and T1=−A1/(2B0)+A0 B1/(2B0²)∼1/(108ε²), with remaining terms O(r²/ε³). The earlier leading logarithmic result gives log(1/r)∼1/(6ε), so multiplying T and m0 gives
ℒ = g/ε + [1/36−1/108+o(1)] r/ε²
   = g/ε + [1/54+o(1)] r/ε².
Both terms at order r/ε² are necessary; dropping the m0 tail gives the wrong drift.

## Exact physical endpoint expression
Use the pinned Hermite density identity from the [earlier far-left-root proof](FOUR_TERMINAL_ROOT_FROM_MINUS_INFINITY.md), valid pointwise for physical t<1<b. Let p=1−q=aδ−ηδ²/2 and write
I0=∫₀¹ dx/√[x(1−x)(1−qx)],
I_left=∫₀¹ (1−x) dx/√[x(1−x)(1−qx)].
The actual endpoint D(0) has sign opposite to Q=(AC+BC)I0−BC I_left (all omitted factors positive after recording that minus sign). Elliptic estimates needed here are
I0=log(16/p)+O(p log(1/p)), I0'=−1/p+O(log(1/p)),
I_left=2−(p/2)log(1/p)+O(p), I_left'=−(1/2)log(1/p)+O(1),
with prime denoting p-derivative. For I0 use y=1−x and subtract [√y√(y+p)]^−1 before integration; its integral is log(4/p)+O(p), and the difference tends to ∫₀¹[(1−y)^−1/2−1]/y=2log2 with O(p log) error from splitting y at p. Indeed the x^{-1/2} difference is O(y) near y=0 and integrable near y=1, and the replacement y+p−py→y+p has relative error ≤p and hence O(p log). Differentiate the actual integral for I0': compare −(1/2)y^−1/2(y+p)^−3/2 on 0<y<1, whose extension to infinity integrates to −1/p, with difference O(log) by the same comparisons. For I_left', direct differentiation yields −(1/2)∫√x√(1−x)(1−qx)^−3/2, with the logarithmic coefficient from ∫√y(y+p)^−3/2. Integrate this derivative from the exact endpoint I_left(0)=2 to obtain its expansion.

Under b=(1−δ)^−1, t=(1−ηδ)/(1+ηδ), define U=(AC+BC)/δ² and V=BC/δ². Exact symbolic algebra (below) verifies U(0)=48aε, U_δ(0)|_{ε=0}=−80/9, V(0)=24a(g+4ε), V(0)|_{ε=0}=8/3. Coefficients and further derivatives are bounded nearby.

## Drift and exact equality
Put δ=L_c r exp(θ r/ε²) for a bounded real θ. Then log(16/p)=ℒ+4−θ r/ε²+O(δ). In M=Q/δ²=U I0−V I_left the unshifted terms 48aε(g/ε+4) and −2V(0) cancel exactly. The r/ε² correction to ℒ and the explicit θ shift contribute [16/27−32θ+o(1)]r/ε; the physical δ correction in U I0 contributes (−40/27+o(1))δ/ε and the elliptic deficit in −V I_left contributes (+4/27+o(1))δ/ε. Other terms are o(r/ε) uniformly for bounded θ. Hence
M = [16/27−(4/3)L_c−32θ+o(1)] r/ε.
At exact equality θ=0 the coefficient is negative, since L_c>4/9 already from γ>0 and e<3. Thus actual D(0)>0. For each fixed ε and δ at this equality, the earlier exact negative-phase Laplace tail identity gives positive eventual sign of G and H; this is not a uniform finite-S claim.

Throughout δ/(L_c r)∈[1/2,2], differentiating the exact expression with respect to log δ at fixed ε yields ∂_{log δ}M=−48aε+O(δ log(1/δ))<0, using the above elliptic derivative estimates. The θ-dependent opposite signs give a unique Q=0 there by continuity and strict monotonicity. Its θ value converges to 1/54−L_c/24, as asserted. The quantity here is the D(0) threshold, not a finite-phase multiple root or a uniform crossover census.

## Exact coefficient replay (Python 3 and SymPy; no inputs)

An independent replay reproduced the physical jets and the limiting ratio coefficient \(1/108\).

```python
import sympy as s
b,t,d,E=s.symbols('b t d E')
A=b*(b-1)*((b+5)*t*t+(10*b-2)*t-7*b-7)
B=-b**3*(1+t)**2+b*b*(-12*t*t+10*t+6)+b*(15*t*t-18*t+7)+10*t*t-14*t
q=lambda P:s.cancel(P.subs({b:1/(1-d),t:(1-E*d)/(1+E*d)})/d**2)
U=q(A+B); V=q(B)
a=E+s.Rational(1,2); eps=E-s.Rational(1,6);g=E*(1-2*E)/a
assert s.factor(U.subs(d,0)-48*a*eps)==0
assert s.factor(s.diff(U,d).subs({d:0,E:s.Rational(1,6)})+s.Rational(80,9))==0
assert s.factor(V.subs(d,0)-24*a*(g+4*eps))==0
assert V.subs({d:0,E:s.Rational(1,6)})==s.Rational(8,3)
print('PASS physical endpoint jet')
```
