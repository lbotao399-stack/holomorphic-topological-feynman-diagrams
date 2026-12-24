# N4 approach to the opposite antipodal face q=1

The shape ray has direct angles θ(q−1), θ(q+1), rear subdivided pin −1, and 0<θ<π/2. At q=1 the direct pin at +1 and the rear subdivided pin are antipodal; the third pin is the direct pin at angle 2θ. This is a genuinely different boundary face from c=cosθ=0 at fixed q, because its inward Dirichlet exponent is +1/2 rather than −1/2. The first coefficient scalar below is F=9J₅−J₃ in original undivided Dirichlet normalization.

## Exact beta cut at q=1

Set w=cos(2θ), a=sin(2θ)>0. Choose Cartesian X inward normal to the diameter from −1 to +1 and Y along that diameter toward +1. Let t be the third direct share; then X=at, Y=t(w+v), and the two diameter shares are [1−t±tv]/2 with the plus sign for the direct pin +1. The Jacobian from (t,Y) to the two free simplex shares is 1/2. After Y=t(w+v), weighted simplex measure is
(1/2)t^(3/2) [(1−(1−v)t)/(1−(1+v)t)]^1/2 dt dv.
The domain is 0<t<1/(1+|v|), and the kernel is t^−L [a²+(w+v)^2]^−L/2. This starts in the absolute convergence strip and defines the same radial finite part after continuation.

Writing b=|v|, A=(1−b)/(1+b), and p=t(1+b), the two t beta integrands are (1−Ap)^1/2(1−p)^−1/2 for v≥0 and (1−Ap)^−1/2(1−p)^1/2 for v≤0, with radial exponent λ−1, λ=5/2−L. For L=2s+1, s=1,2, set
P_(s,+)(A)=Σ [(-1/2)_j B(λ+j,1/2)/(π j!)] A^j,
P_(s,−)(A)=Σ [(1/2)_j B(λ+j,3/2)/(π j!)] A^j.
Their first nonzero (degree, coefficient) are (1,−1/2),(0,−1) for s=1 and (3,−1/16),(2,−3/8) for s=2, in (+,−) order. The remaining ratios follow from the consecutive Pochhammer and beta factors. Writing D_±=(1±w)+(1∓w)A², one obtains
J_(2s+1)=π 2^(s−2) ∫_(-1)^1 √(1+A) [P_(s,+)(A) D_+^(−s−1/2)+P_(s,−)(A) D_−^(−s−1/2)] dA.
Indeed db=2(1+A)^−2 dA in absolute value and (1+b)=2/(1+A), while 1+b²±2wb=2D_±/(1+A)^2. On A=2u²−1 this is 2√2π · 2^(s−1) times the u-integral with weight u². The discarded factor for the F checker is the same positive 2√2π in both channels.

After the first negative coefficient or the first following positive coefficient, the absolute consecutive series coefficient ratio is at most (j/(j+1))²; cross-multiplication proves the four inequalities directly (they already hold for j≥4). Thus beyond M=192 the absolute power-series tail on |A|≤1 is ≤M|p_M| |A|^(M+1). This geometric factor in A is retained in each integration subcell. In the real evaluation, combine the two s rows before division if desired. Its derivative with respect to w has the paired numerator [(3/2)P_(1,±)D_±−45P_(2,±)] / D_±^(7/2), times ±(1−A²) and u². The angular denominators are positive uniformly on every specified compact w range, so differentiating under this one-dimensional integral is legitimate. Directed interval sums are over the fixed u coordinate and have no unverified branch choices.

## Transfer from the boundary into q<1 and the exterior sheet

At fixed θ away from 0 and π/2 choose the chord through the rear pin and the lower direct pin, and orient X inward normal to that chord, possibly reflecting X. For q<1 near one, the chord lies just outside the origin at signed distance −ε with ε=sin((1−q)θ/2), and its two nearby simplex shares are uniformly positive on a fixed neighborhood of origin. The third direct share vanishes at the chord and has exponent +1/2. After reflecting X the local density is therefore (ε−X)_+^(1/2) times an analytic positive factor in geometry and coordinates. This branch is the genuine physical origin-interior one.

Uniform radial finite-part transfer is the same fixed Cartesian split argument as in the quantified skew endpoint proof, with the following change in the beta identity. For shape α=3/2 the regularized full line monomial factor is
ε^(z+j+α) B(z+j+1,α) [1−sin(πα)/sin(π(z+α))]
=ε^(z+j+3/2) B(z+j+1,3/2)(1−sec πz).
For α=3/2 the entire unrestricted integral need not have an absolute common strip. For the proof keep α variable, start in the common strip for 0<Re α<1, split at X=0, and subtract the fixed negative tail from the resulting full-line beta expression. The finite-cutoff original integrals are analytic for Re α>0, Re(z+j)>−1, while the beta and fixed-tail expression is jointly meromorphic in (α,z). Equality therefore continues to α=3/2 and the target z by this finite-cutoff identity; in particular no convergence strip for the unrestricted negative half-line at α=3/2 is claimed. Reflection of the Gamma function gives the displayed bracket. The factor kills the negative even powers at value and the analytic logarithms at z=0 by the same double zero; its fixed-tail coefficients are regular since all their denominators have half-integer offsets. The compact rectangle vertical Taylor/meromorphic continuation argument is identical to the earlier endpoint derivation and is uniform in θ near any fixed interior θ. It follows that this boundary cut is indeed the continuous, locally analytic one-sided limit from q<1, not an exterior unsigned integral.

For q>1 near one at fixed θ, the origin is outside and the same chord is at distance +ε=sin((q−1)θ/2). All ordinary radial moments now exist, with no interior finite part. The local density is (X−ε)_+^1/2 times an analytic factor approaching D₀=1/(2 a^(3/2)) at origin (the two antipodal shares are both 1/2 there; X=at and Jacobian is 1/(2a)). Scale X=εu and Y=εv. By ordinary dominated convergence on u≥1, v∈R,
ε^(L−5/2) J_L → D₀ B(1/2,(L−1)/2) B(3/2,L−5/2),  L=3,5.
Indeed the template integral is (u−1)^1/2(u²+v²)^−L/2 and its absolutely convergent value is the displayed product; the outer compact part with |Z| bounded away from zero is O(1). Hence ε^(5/2)F→3π/(8a^(3/2))>0. At w=.75 the internal boundary finite part is strictly negative by the directed certificate, so this is a genuine geometry-driven sign/sheet transition when the origin leaves the triangle. It is not a claim about the number of roots in the physical q<1 chamber.

## Exact high boundary root bracket and physical continuation

The directed replay uses degree-192 beta series and 8192 closed u cells, with nonnegative clamping of exact A² and the geometrically refined coefficient tails. The normalized F intervals (positive 2√2π removed) have numerators over 2^96:
- w=.630: [63138691459930913520575167,270997171703652752674136567], strictly positive.
- w=.660: [−241774780291836813707785676,−7670445992862050410627670], strictly negative.
- w=.750: [−1787501377987069195081469379,−1424714959931986081704753808], strictly negative.

On every w subbox of width .002 in [.630,.750], the derivative is negative; the maximum directed upper numerator is −7004372773127688396976390393/2^96. Consequently the q=1 inward boundary cut has exactly one simple root in [.630,.660] and no other root in [.630,.750]. The same compact signs and derivative orientations transfer by real analyticity to every fixed q<1 sufficiently close to 1, parametrized by w=cos(2θ). In c=cos θ this root is in [√(163/200),√(83/100)] and hence lies strictly above .902. In the small-aspect census the high root was below .902. This is an actual displaced simple branch at large aspect, not a duplicate root count or proof of behavior outside this bracket. No next-coefficient sign is asserted here.

Exact standalone replay SHA-256 `54fa025f02e96169c4401c04f432b73e15625479bfa142dc3ab1f23e90a7004f`, 2769 ASCII bytes with LF and no final LF. Signs and derivatives were directed in one bounded run; the explicit failure guards were then added without changing the computed bounds.

See [`check_N4_unit_aspect_boundary_high_root.cjs`](check_N4_unit_aspect_boundary_high_root.cjs).

The neighboring Node CLI check passed independent cold replay. This is a sign change between different radial domain sheets at loss of interiority; the total root count in q<1 was not determined by this argument.
