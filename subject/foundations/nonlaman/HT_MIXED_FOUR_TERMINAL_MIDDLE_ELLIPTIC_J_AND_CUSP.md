# Middle-threshold matching gives a geometric j-invariant and an actual large-c cusp coefficient

Fix distinct real collinear pins 0<a<b<c, one normalized source β, and the same physical direct first-cut path and increasing-v matching convention as the corrected middle-threshold notes. Put h0=b², e=h−h0, y=v−a−b, r=(c−b)(1−θ)/y, E=e/y. The actual CCW local defect is -2πi times R0+eR1+... . This note concerns the curve in the **local matching coefficient**, not the full global amplitude's ordinary or exponential Gauss–Manin rank.

## Geometry and exact degeneration scale

The middle-threshold angular square root is P0=1+λr with λ=(a+b)/(c−a)>0. Clearing it against the arcsine measure gives Y²=r(1−r)(1+λr), whose distinguished real cycle traverses r from 0 to 1. Under x=−λr, y=λY the standard Weierstrass form is y²=x(x−1)(x+λ). Standard discriminant and c4 computed from these three cubic roots are Δ=16λ²(1+λ)² and c4=16(1+λ+λ²). Thus
j=256(1+λ+λ²)³/[λ²(1+λ)²]=256(u+1)³/(u+2), u=λ+λ^−1.
The last expression is strictly increasing for u≥2, so on λ>0, j determines λ up to inversion and reaches 1728 exactly when λ=1. Over C this is the elliptic isomorphism invariant; it does not identify the marked real cycle, rational insertion, source exponential, or original physical orientation for any pair with equal j. The condition λ=1 is the lemniscatic shape c=2a+b, but the present degeneration leaves that family. In particular, as c→∞ at fixed a,b (rather than scaling all pins), the unnormalized curve approaches the nodal Legendre cusp: λ→0, j/c²→256/(a+b)². We use only this cusp, not a degeneration h→b² simultaneous with c→∞ without first extracting the local jet.

## Actual cusp coefficient (including finite source)

The exact endpoint densities in the original v chart give common angular prefactor
C(a,b,c)=[(b−a)^(3/2) sqrt(c−a) sqrt(c−b) (2b)^(3/2)]^-1
times sqrt(P0)/sqrt(r(1−r)). The two square roots in the reduced F,H factors are
sqrt(1−yr/(c−b)) · sqrt(1+[-E/(b−a)+Ey r/((b−a)(c−a))]/P0).
The source estimator is K=[b(a+b)+a y+Ey](1−r)/(2b+y−E), so K0=(a+b)(1−r)/2. All of these factors are analytic in τ=1/c near 0 on a fixed small (y,E) polydisc for fixed 0<a<b, uniformly in r∈[0,1] after removing the integrable arcsine poles. Passing to τ=0 in their finite Taylor coefficient extraction is justified by ordinary holomorphic uniformity and gives an O(τ) error on the normalized local coefficient, uniformly for β in any compact set. Thus for the actual R0(c,β) (local matching coefficient at each finite c),
R0(c,β) = [π/((b−a)^(3/2)(2b)^(3/2))] H_{a,b}(β) / c + O(c^-2),
where H_{a,b}(β) is elementary arcsine averaging after putting x=1−r:
H = E_arc[ sum_(j=0)^3 V_j(x) G_beta^(j)((a+b)x/2) ].
This is an actual physical fixed-threshold cusp asymptotic, not just an elliptic curve discriminant. If H vanishes at a source/shape, the assertion is only the displayed O(c^-2), with no nonzero claim for the leading coefficient there.

The V_j at τ=0 follow by a finite exact rectangle applying R0=4b²L1+8b⁴L2/3−2b²M0, and are
V0=[−32ab²+32b³+x²(75a³−31a²b+65ab²−85b³)]/[96(a−b)],
V1=x(a+b)[−32b²+x²(15a²+14ab+31b²)]/96,
V2=−x⁴(a−b)(a+b)²(9a−7b)/96,
V3=−x⁵(a−b)²(a+b)³/96.
The standalone h_middle_large_c_elliptic_cusp.py derives these via exact rectangular coefficient arithmetic rather than substituting a numerical large-c pin. The finite-source expression is also an explicit finite sum of confluent hypergeometric functions. For a monomial x^k in V_j, let A=(a+b)/2. The averaging operator applied to that term is
E_arc[x^k G_beta^(j)(A x)] = [(1/2)_k/k!] · β^j/(j+1) · {}_2F_2(k+1/2,j+1;k+1,j+2;Aβ),
with rising Pochhammer symbols. This follows by expansion of exp(β t Ax), exact arcsine moments, and ∫_0^1t^(j+n) dt=1/(j+n+1), absolutely convergent for every finite β. It is a normalized cusp period, not a closed formula for finite c.

At zero source H_{a,b}(0)=(225a³−93a²b−61ab²+b³)/[768(a−b)]. For (a,b)=(1,2) this equals 197/768, so R0(c,0)=197π/(6144c)+O(c^-2). Over all fixed ratios s=b/a>1, the numerator shape cubic s³−61s²−93s+225 has exactly two simple positive roots, one in (1,2), one in (61,64): these signs and Descartes' two variations suffice. The leading zero-source cusp coefficient, with negative denominator a−b, is negative on the two outside intervals and positive between. This is a sign theorem for the leading large-c coefficient, not a finite-c root cover or global-order promotion. This exhibits information not supplied by the lemniscatic j, by uniform scaling, or by the prior zero-source finite-shape quartic.
