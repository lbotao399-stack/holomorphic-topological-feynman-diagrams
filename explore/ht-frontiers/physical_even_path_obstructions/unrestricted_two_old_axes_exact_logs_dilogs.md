# Two more unrestricted old active widths: exact logs and dilogarithms

After the full all-positive-axis elimination of [all added and return widths](unrestricted_original_widths_exact_beta_elimination.md), the actual signed old active kernel of every even path family admits two more exact **independent all-positive** integrations in old active x=(0,8) and y=(1,2), keeping z=(2,3) and the moving-width parameter w=(5,6). The x step is algebraic plus at most a single logarithmic/arctangent channel; the y step admits ordinary weight-at-most-two formulas with algebraic letters. The x logarithmic coefficient is provably nonzero in the actual ten-loop fixed-source sector at a named positive fixture. A genus-one cross-ratio obstruction for a specified marked y conic system in the remaining z variable is distinct from physical survival through the complete y integral. No z MPL or non-MPL assertion follows from this note.

## Exact x integration on the physical positive germ

Write old deletion determinant a=a0+a1 x and contraction cofactor d=d0+d1 x, with remaining positive y,z,w fixed. The exact collapsed signed kernel is a finite sum rational in active variables, divided by powers of a,d and √a. All a0,a1,d0,d1 are positive: they are coefficients of the positive determinant polynomial for independent cycle columns x and the old return in the positive complementary old precision. At x=0 let e project to old return column and u be the x column including its sqrt(1000) time normalization. The determinant lemma for two rank-one updates gives
```
a1 d0−a0 d1 = ℓ²,    ℓ = uᵀ adj(A0 at x=0) C_e.
```
Indeed with inner products in the inverse zero-width precision, a1=a0 (u,u), d0=a0(e,e), d1=a0[(u,u)(e,e)−(u,e)²]. Set U=√a and use x=(U²−a0)/a1, dx=2U dU/a1. Then d=(d1 U²+ℓ²)/a1. Consequently the total density becomes an even rational function of U times dU, with poles only at U=0, U=±iℓ/√d1, or infinity. The involution U→−U sends the differential to its negative, so residues at its fixed points 0 and infinity vanish and the two other residues are opposite. In generic positive parameters ℓ≠0; ℓ=0 is interpreted by the original continuous limit (it need not have separately regular displayed terms).

Let ρ=Res_{U=iℓ/√d1} in the complete signed differential. Partial fraction decomposition is a rational derivative plus
```
ρ d log ((U−iℓ/√d1)/(U+iℓ/√d1)).
```
The definite endpoint of the logarithm at infinity has limit zero on the branch reached from large positive U, so the complete x integral is an algebraic part plus
```
−ρ log [(√(a0 d1)−iℓ)/(√(a0 d1)+iℓ)]
      = 2iρ arctan(ℓ/√(a0 d1))
```
on the physical real branch. The rational endpoint at infinity is its finite limit, since the full density is absolutely integrable and higher principal parts give vanishing inverse powers there. For example choose the rational primitive with constant zero at infinity; there is no polynomial growing part after subtracting the log differential. The two possible square-root signs simply interchange the poles and opposite residue. The repeated-root special cases follow by specialization from the original positive integral and the uniform envelope in the unrestricted Beta theorem. This is an exact signed reduction independent of how many terms are used in a marker basis.

For actual ten loops at ξ0=1000,g0=1, y=z=w=1, both primes certify √a(x*) Res_{d=0}(F dx)≠0, with the same fixed normalization as the unrestricted Beta theorem:
```
p=1000003: 511407
p=1000033: 926309
```
Here x*=−d0/d1, and the normalization removes the nonzero algebraic branch factor at that point. No other log channel can cancel it because the rational derivative has zero residues and the two conjugate residues are already combined in the displayed one log. Its argument is nonconstant as the held y varies at z=w=1: ℓ²/(a0d1) at y=1 and y=2 is respectively
```
16445089071596937711907725427576269410064001/16497680270468263015598765215790139246005000
65600616674105262035202102112208995788072001/57607183097760808653185753135980873322006000.
```
Therefore the actual x endpoint function is not algebraic in those varying held data: on a common compact algebraic cover the logarithm of a nonconstant meromorphic letter has nontrivial additive continuation, while its nonzero algebraic coefficient and the algebraic part return after a fixed finite power. This is not a numerical transcendence claim about the value at y=z=w=1.

## Exact y integration and endpoints

At fixed z,w, a0(y) and d1(y) are affine with positive slopes a0_y,d1_y by positive independence of the corresponding active columns. All displayed x primitive terms are rational in y, U0=√a0(y), V=√d1(y), and the one logarithm just defined; ℓ(y) is affine, by rank-one adjugate dependence. No other radical is needed by the elementary rational primitive algorithm; its poles are just the three displayed points. Set γ=d1_y/a0_y>0, δ=d1(0)−γ a0(0), so V²=γ U0²+δ. The single rational conic parameter
```
T=V+√γ U0,  V=(T+δ/T)/2,   U0=(T−δ/T)/(2√γ)
```
rationalizes both roots simultaneously. It is strictly increasing from the positive algebraic endpoint T0=√d1(0)+√γ√a0(0) to +∞. Thus the actual y form is rational + rational times log(rational) in T, with coefficients algebraic over z,w. Exceptional δ=0 has the direct proportional-square-root parametrization, also covered by the same positive T formulas. Rational partial fractions and integration by parts reduce nonsimple rational poles multiplying the logarithm to rational/log primitives. The simple-pole remainder integrates dlog(T−c) times a log of a rational function, hence to weight-at-most-two ordinary iterated integrals, equivalently log products and ordinary dilogarithms with algebraic arguments. Branches are fixed by continuation of the positive contour from large T, with conjugate numerator/denominator at each real positive T; no asserted branch of a symbolic formula jumps across ℓ=0. At an apparent x coefficient pole on the path, take the paired one-sided limits in the original whole integrand, which is smooth there as the physical x integral with uniform absolute envelope. One may split the positive T interval first, continue each rational/log piece on contours if needed, and then take common finite parts; the sum is the original convergent integral, not independent divergent terms. Lower and upper definite endpoint convergence follows from Fubini and the same (1+x)^−5/2(1+y)^−5/2 majorant of the full signed form before both eliminations, not from numerical cancellation. This proves an exact all-y algorithm with no residual y quadrature. It does not demonstrate that weight two survives y integration.

## A genuine genus-one cross-ratio for a marked coordinate system, not a surviving period claim

Retain on the rational y conic these four labeled points: its two infinity points T=0,∞ lying above y=∞, and T±=√d1(0)±√γ√a0(0), the two y=0 lifts with common V sign and opposite U0 sign. Their coordinate-invariant cross-ratio is T+/T− (up to the conventional inversion), namely (1+√S)/(1−√S), with S=a0(0) d1_y/[d1(0) a0_y]. The actual remaining z dependence at w=1 gives four distinct affine determinant roots, exactly:
```
a0(0):  −7050097049003/4034092090021001
d1(0):  −8051105079021001/4033095111046005000
a0_y:   −4046152200109021001/1015063108077018001000
d1_y:   −1010279280511501/2010516758501000 .
```
Each is simple and all are finite; S is degree two over degree two and has four distinct odd-order branch places. Hence the cross-ratio generates the genus-one field C(z)(√S). If a single genus-zero cover simultaneously rationalized this **full marked tetrad**, its cross-ratio would give a nonconstant map from a rational curve to that genus-one cover, impossible by Riemann–Hurwitz. This does not exclude another reduction that omits a conjugate endpoint/infinity point, reduces after signed cancellations, or uses different covers. It is not an obstruction for the definite physical y-integrated function or the later z period unless actual survival of this marked information is established.

## Two exact replays

From the repository root, set `PYTHONPATH=code` and use SymPy and Python; run the first script with prime 1000003 or 1000033. Actual columns and signed 1240 minor sum are used. The b degree≤11 and x degree≤12 are the proven numerator bounds (the x own-slot adjugate numerator is independent of x by the rank-one update identity; the gain applies after clearing the maximum eight current inverses); extra b and x nodes certify the rational reductions. At the exact residue the local variable d=d1(x−x*) is simple; the script performs finite Taylor extraction including the a half-power. Typical 22–31s. The second script has no arguments and returns the exact four distinct marked conic root positions in under 1s.

Source: [`replay_unrestricted_old_x_signed_log_residue.py`](replay_unrestricted_old_x_signed_log_residue.py).

Source: [`replay_unrestricted_old_y_marked_tetrad.py`](replay_unrestricted_old_y_marked_tetrad.py).
