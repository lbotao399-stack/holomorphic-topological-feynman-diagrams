# Finite-H bridge below the small-ratio layer threshold and a joint bounded-phase crossover

Use the actual separated middle matched source, b=1+h, t=1−hy, h↓0, positive normalization mathcalH with canonical phase ξ as in the small-ratio layer theorem. Two new conclusions:

1. On **every compact y interval in [3/10,1/3)**, all sufficiently small h>0 have exactly one simple real original-H zero over the entire real phase line. It lies at positive phase and follows the unique positive layer root, with v=(y+1)hξ/2. The sufficient h threshold may depend on the compact interval.
2. In the joint threshold limit y→1/3 and (y−1/3) log(1/h)→λ∈R, the actual bounded-phase response obeys
mathcalH(h,y,ξ)/√h → [√(3/2)/(18π)](1−3λ) ∫₀¹ e^(ξr)dr,
locally uniformly on real ξ, also after one fixed ξ derivative. Thus each bounded-phase interval has strict positive sign for λ<1/3 and strict negative sign for λ>1/3, eventually. At λ=1/3 the leading limit is zero and no finite phase root is asserted. This exposes the breakdown of a fixed compact positive layer v approximation as the lower layer root approaches zero.

## Fixed compact wedge below y=1/3: original H, not just a layer count

Write δ=1−x, L=1+ℓ δ/h with ℓ bounded positively on a compact y interval. The general exact numerator for U0 after factoring h starts
−8(y+1)[(6y−2)δ+3h y(y+1)],
with denominator comparable to (h+δ)². Because y is bounded below 1/3, the δ coefficient is uniformly positive; therefore U0≥c h/δ on Mh≤δ≤δ0 with fixed sufficiently large M and small fixed δ0. Any opposite sign in the inner δ≤Mh strip contributes only O(√h) in bounded phase, or O(√h/ξ) for ξ≥1. The bounds |U0|≤C h/(h+δ), |U1|≤C hx, |U2|≤C hx²(h+δ), |U3|≤C h³x⁵ hold uniformly here from the same total degrees of the generalized rectangle. The other marks cannot offset the collar log. Consequently the earlier explicit outer exclusion proof applies with its signs tracked as follows:

- At bounded real phase the collar gives strictly positive √h log(1/h) order, with opposite contributions O(√h).
- For positive ξ≥1 with hξ→0, use the positive collar Mh≤δ≤min(δ0,1/ξ), giving +c√h/ξ log(1/[h(1+ξ)]) while all potentially negative pieces are O(√h/ξ) by the same independent x,v moment bounds. Hence the sign remains positive along every such sequence.
- In the negative tail s=−ξ≥1, C is positive of order √h log(1/h) uniformly on the y compact: the scaled polynomial row A+B m tends to 4(3y−1)(y+1)<0, and its prefactor is negative. The endpoint estimate s mathcalH−C=O(√h s^(-1/2))+O(√h log(1/h)·poly(s)e^(-s/2)) persists uniformly (the x=0 signed ratio (1,−2,0,0) is exact for all y). Thus H stays positive for sufficiently large negative phase; bounded phases were already handled.
- For positive v=(y+1)hξ/2→∞ the top mark U3=−h³ y x⁵/12 remains strictly negative uniformly, and the same double-corner rescaling shows it dominates all lower marks. This excludes any roots in that outer direction.

Therefore all real zeros lie in a common compact window of positive v. The previously exact unique simple layer root on each y in [.3,1/3) is isolated uniformly on a compact y interval by continuity and simplicity. Uniform C¹ convergence of the exact rectangle to the layer then gives precisely one actual simple root with the stated layer limit, and none outside. This does not extend a fixed h threshold uniformly up to y=1/3.

## Critical bounded-phase logarithmic law

Let δ=1−x, a=1+y, α=(b−t)/[(b+1)t]∼ha/2, so L=[(b+1)t/(ha)](δ+α). Divide U0 by h and perform the exact partial fraction division in δ:
U0/h = R_h(x)+p_h/(δ+α)+q_h/(δ+α)².
Here R_h is polynomial in x with parameter-analytic coefficients near (h,y)=(0,1/3); the residues are the value and derivative of the exact numerator (δ+α)²U0/h at δ=−α. The replay verifies
p_h=−(y+1)(3y−1)/24+O(h),   q_h/α=−(y+1)/24+O(h)
uniformly near y=1/3. For j=1 the analogous double and simple residues are O(h²) and O(h), and for j=2 the simple residue is O(h²), directly from total-degree-two numerators on (h,δ); none contributes to the bounded-phase limit. j=3 also vanishes after U3/h.

After factoring out √[(b+1)t/(1+y)]/π from mathcalH/√h, the simple-pole kernel is 1/√[δ(δ+α)] and the double-pole kernel is 1/[√δ(δ+α)^(3/2)], acting on x^(-1/2) times the smooth phase factor. Their full integrals in δ are log(1/α)+O(1) and 2/α+O(1). Replacing the test factor by its value at x=1 costs O(1) and O(log 1/α), respectively, uniformly for bounded ξ (and its derivative), since the difference is O(δ) near that endpoint and integrable at x=0. Thus the limiting simple and double pole contributions are −(λ/6)I(ξ) and −(1/9)I(ξ), where I(ξ)=∫₀¹e^(ξr)dr. The polynomial regular part converges by dominated integration, since √[(δ+α)/δ] is bounded by a fixed integrable endpoint factor independent of small h.

The critical regular bulk has the exact three polynomial rows
P0=35x³/24−5x²/72−1/9,
P1=x(7x³−11x²/3−4/3)/6,
P2=x⁴(x−1)/6.
P0 is the canceled regular quotient at y=1/3; P1,P2 are the frozen U_j/h polynomials. With u=xr, integration by parts j times yields the ordinary bulk density
Σ_j (−∂u)^j[u^j∫_u^1 P_j(x)x^(−3/2−j) dx]=1/6
identically, as the replay verifies. The j=1,2 needed boundary terms vanish at both ends, despite the individually integrable u^-1/2 pieces. Thus this bulk contributes +(1/6)I(ξ). Summing bulk +1/6, double-pole −1/9 and logarithmic −λ/6 gives (1−3λ)/18, and the prefactor tends to √(3/2)/π, proving the stated joint law. This law classifies bounded phase only, not the full real zero count on h-dependent y sequences or any coincident-pin h monodromy.
