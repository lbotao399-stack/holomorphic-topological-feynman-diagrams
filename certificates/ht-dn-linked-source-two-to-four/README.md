# One global simple maximum for the fixed-source linked DN elasticity
## Compact adjacent source strip 2 ≤ λ ≤ 4

**Theorem.** On this closed source interval, the fixed-b linked DN
elasticity Ξ(p)=G(p)/H(p), p>0, has exactly one critical point,
a simple maximum, and is strictly increasing before it and
strictly decreasing after it. This is the positive fixed-source
shape ratio only, not the signed Gaussian/primitive DN observable.

### Definitions and exact native inputs

Use u_j=λ^(2j)/(2j)!, ρ=Σu_j ρ_j, Δ=Σu_j δ_j, and
  H=Δ+∫ ρ(X) A(pX)dX, G=∫ ρ(X) g_scalar(pX)dX,
where A(s)=E[1-exp(-sT)], g_scalar(s)=E[sT exp(-sT)], and
T~BetaPrime(3/2,1/2). All integrals in X are on [0,1].
For D=p d/dp, DH=G; Δ>0 and H>0. Let J=H DG-G², whence
DΞ=J/H² and DJ=H D²G-G DG.

The checker builds native ρ_j in the validated positive Catalan
row and checks every retained coefficient against the signed
Lagrange forward difference. It differentiates its primitive
to recover raw density coefficients, verifies the independent
low native moment pins, and uses exact
  M_(jn)=∫ X^(n/2)ρ_j(X)dX.
Nonnegativity and c_M,j≤1 imply 0<M_(jn)≤1. Taking j=0..18,
first omitted weight ≤4^38/38!, subsequent ratio ≤16/(39*40);
the total is below 2e-18. Every discarded derivative receives
its own signed envelope (H:1; G:1; DG:2; D²G:8).

### Early sign, analytically

For h=√p, c=2/√π, a=cΣu_j M_(j1), d=3Σu_j M_(j2),
the exact scalar heavy-endpoint bounds give
 H≥Δ+2ah-dh², G≤ah, DG≥ah/2-dh².
Here cosh(λ)<30 since e<11/4 and e^-4<1. The zero-mode moments
are M_(01)=256/525 and M_(02)=7/25; c_M,j≤17/100 for j≥1.
Using 1<c<6/5 yields 12/25<a<7, d<16. Also
 Δ≥(13/100)*λ²/2≥13/50. For h≤1/128 the lower factors in
H DG are positive, so expansion of their product cancels a²h²
precisely against the upper bound for G². Consequently
 J/h ≥ Δ(a/2-dh) -(5/2)adh²+d²h³
     > (13/50)(23/200) - 280/16384 >0.
No extrapolation from computed h is involved.

### Middle sign/derivative cover, exact directed arithmetic

The definite integral of the scalar kernel is explicitly
 L(s²)=E[e^(-s²T)]=(1+2s²)e^(s²)erfc(s)−2s/√π.
If a_n are the coefficients of e^(s²)erfc(s), then
 a_0=1, a_1=−2/√π, a_n=2 a_(n−2)/n.
L(s²) has coefficient (n+1)a_n. Combining terms analytically
against the exact M_(jn) eliminates both quadratures; applying
D=h/2*d/dh contributes (n/2)^k to the kth derivative.
The constant coefficient in H is the exact reconstructed δ_j.

At h≤1 take degree 40. The first omitted odd/even envelopes
for derivative orders k≤3 are 2*42*(41/2)^3/20! and
43*21³/21!. The two-step ratios are below 1/8
by ((n+3)/(n+1))*((n+2)/n)^3*2/(n+2).
At h≤3 use degree 120 instead, with first envelopes
2*122*(121/2)^3*3^121/60! and 123*61³*3^122/61!,
and two-step ratio ((n+3)/(n+1))*((n+2)/n)^3*18/(n+2)
below 1/6 from n=121, decreasing. Both summed envelopes are
<1e−12 per retained modal quantity. Derivatives of the midpoint
rows on h≥1 use d_h=2D/h and Taylor remainder bound
|d_h²|≤(4|D²|+2|D|)/h². For scalar A, absolute |D^n A|
is bounded by the nth Fubini number, n=1..5 namely 1,3,13,75,541:
expand D^n exp(-y) in Stirling coefficients and use y^k e^-y≤k!.
This gives 14,58,326,2314 times the modal mass/hl²
for H,G,DG,D²G on each whole h-cell. The first h-derivative
bound for D²G uses |D^4 A|≤75 times modal mass, not a falsely
exact fourth derivative. All arithmetic outward, 384-bit scale;
pi is bounded by the exact Machin alternating rational sums.

The frozen checker covers the closed (λ,h) rectangle
[2,4]×[1/128,3] by rationally controlled bisection. At every
accepted leaf H>0 and at least one of strict J>0, strict J<0,
strict DJ<0 holds throughout the whole leaf. The successful
root replay recorded 7,074 middle visits and 4,305 accepted
leaves: 317 J+, 3,198 J−, 790 DJ−. These counts are an audit
receipt, not substitutions for the exact inequalities.

### Late sign, analytic propagation from a verified endpoint

The checker also gives actual DG(9)<0 and verifies that
 V=(1−3X)q+X(1−X)q', q=ρ/(1−X)^2,
has V(0)>0>V(1) and that every zero of V is strictly downward.
It bounds V,V' in common degree 39 exact Bernstein rows for the
retained modes and includes the omitted pointwise tail. For
N=2j+3 and d=N−2, the positive native row and c_M,j≤1 give
 ||q_j||≤M=(N+1)N(N−1)/2, ||q_j'||≤dM, ||q_j''||≤2d(d−1)M.
Thus sup(|V_j|,|V_j'|)≤(N+1)^5: use
V'=-3q+(2−5X)q'+X(1−X)q'' and X(1−X)≤1/4. Omitted tail
starts ≤4^38*42^5/38!, with ratio ≤16/(39*40)*(44/42)^5<1/50;
its sum is below 1e−9. Each V root lies in a V'<0 leaf,
because strict sign leaves exclude zeros. This and endpoint
signs prove exactly one downward V crossing X*.

Write W=ρ+Xρ'=(1−X)V; integration by parts gives
 DG(p)=−∫ g_scalar(pX) W(X)dX.
Boundary terms vanish by ρ(1)=0 and g_scalar(pX)=O(√X) at X→0.
The actual scalar g_scalar(e^r) is log-concave: it is the
convolution of e^(v−e^v) with the reflected log-T density
e^(3u/2)/(1+e^u)^2, both log-concave. Prékopa supplies convolution
log-concavity, so g_scalar(pX)/g_scalar(9X) is nonincreasing in X
for p≥9. Because W changes only positive-to-negative at X*,
multiplying by that decreasing positive ratio proves
  ∫ g_scalar(pX)W(X)dX
   ≥ [g_scalar(pX*)/g_scalar(9X*)]∫ g_scalar(9X)W(X)dX >0.
Therefore DG<0, hence J<0, for every p≥9. No finite p sweep is used.

### Unique simple peak

For fixed λ, p↦J(p) is C¹ on p>0 (the exponential handles the
T tails away from pX=0; uniform bounded scalar D-derivatives
and finite mass suffice under the X integral). The early and
late strict signs give a zero by continuity in the closed middle
strip. Every zero belongs to a DJ<0 leaf, so it is simple
downward since p>0. Such zeros are isolated; compactness and
strict endpoint signs make their number finite. Two successive
downward zeros would force an additional zero between them
by opposite one-sided signs. Thus exactly one exists, and
DΞ=J/H² yields strict slopes and an ordinary maximum.

### Replay

Run `python3 -IB check.py` in this directory. The checker prints detailed rational enclosures, followed by `PASS source strip [2,4], all p>0` only after every stage succeeds. The joined earlier source interval and this packet cover `0 < lambda <= 4` at fixed source.
