# Entire equilateral-radius full Haar sign: exact complete atlas

The signed mode-one fixed-shape full radial Haar mass for every nonconstant centered equilateral triple of disk radius 0<r<1 is strictly negative. All isometric placements of the source triple give the same Haar mass. This is for the stated observable and equilateral shapes, not arbitrary triangles or a whole graph. Some individual physical placements are strictly positive, including explicit r=1/2; this theorem concerns full Haar only. Common beta(D) and true phase are positive and stripped in the two exact drivers. At r=0 the normalized signed term is zero.

## Source-radius cover (boundary overlap only)

1. (0,1/100]: analytic small-diameter theorem. Equilateral D=2 asinh(√3 r/(1−r²))≤2√3 r/(1−r²)<3/16. See the small-diameter proof below.
2. [1/100,16/25]: 63 exact consecutive slabs [j/100,(j+1)/100], j=1...63, each with 32×36 outer (x,t) rectangles and entire radius interval propagated. `low.py` below, SHA-256 54a8c25725257b550f1d3e96945f1727a6f935413320a7b7ca6e4316f7ef0a4b, Python fenced code including final newline only. The focused standalone low replay has all 63 strictly negative; largest upper numerator of those 63 is −6653936628417315779180839 over 2^96, in positive-prefactor-stripped 2D normalization. First non-certified by this grid begins .64; those diagnostic slabs are excluded, not interpreted as positive.
3. [16/25,99/100]: EXACTLY 70 width-1/200 slabs [j/200,(j+1)/200], j=128...197. Only overlap with item 2 is r=16/25, and only overlap with item 4 r=99/100. `middle.py` below, SHA-256 fc5f283dc2b53677ecb3a7ee25fa9e221c72ab4606be830cd84d4a330ffb3263. Original scan from .63 through .99 (72 slabs) passed all; separate focused assert replay of [16/25,99/100] EXIT0 with exact largest upper numerator −4424139462003545116398717588316 over 2^96, in nearest-sheet normalization (first slab). Middle and low grid upper numerators use different positive normalization; no need to sum across radii.
4. [99/100,1): fully analytic nearest-folded-sheet comparison the endpoint proof below; uniform δ^6-scaled positive upper .010916 versus retained negative lower .017578125 on δ=1−r≤.01. No unknown asymptotic threshold or numeric approximation required. Exact far stripped asymptotic −π√3 δ³/6144 independently accompanies this.

Dependency: the ideal-angle reduction below proves exact full Haar reduction with beta/phase stripped, right-invariance and the 2D bounded domain. Earlier r=.5 direct certificate is independent corroboration, not needed for global atlas. 

## Why the middle replay is one-dimensional

Fold two nearest anchor angles u=θ+α mod L, w=θ−α mod L with L=2π/3 into [-π/3,π/3]. The map is 3 sheets of the square, Jac |dαdθ/du dw|=1/2, normalized θ prefactor 3/(2π), as in far note. Two distinct nearest-label sheets have α=(u−w)/2+kπ/3 (k=1,2), nearest plus label set to 0 by cyclic relabeling, nearest minus label k. Denominators at relative labels j are D_j(u)=1+r²−2r cos(u+2πj/3), similarly w. Every signed row is product of positive one-variable factors Fplus(u)Fminus(w), with the minus profile cyclically indexed by k. Equilateral equal markers make cyclic relabeling exact. The weight f(α)=sin³α(2+cos2α)=sinα−(sin3α+sin5α)/8. Each distinct sheet integral is thus sum of Im[e^(iνkπ/3) Mν(Fplus) conjugate(Mν(Fminus))] for ν=1,3,5 with 1,−1/8,−1/8, where Mν(F)=∫ F(u)e^(iνu/2)du.

On same-label sheet α either (u−w)/2 or π+(u−w)/2, so f=f(|u−w|/2). Tilt-negation swaps plus/minus profiles preserving signed row coefficients; the signed cross-cell triangles equal under u,w exchange, hence code doubles one ordered version. Put x=tan(u/2), y=tan(w/2); same exact partition both variables enables prefix Fourier moments for i>j (full rectangles, no uncertain order). Entire diagonal square counted once, directly interval [0,3(dx)^3·Iplus·Iminus] for each positive row before its actual signed coefficient. This follows from |u−w|/2≤|x−y|≤dx and f(s)≤3s³. Exact dyadic/algebraic endpoints partition domain even if directed endpoint enclosures overlap.

For each x interval and entire radius slab, hot denominator is evaluated as (δ²+(1+r)² x²)/(1+x²) without subtractive cosine. Cold denominators use cos(u+2πj/3), intersect with uniform r_lo lower since principal angular distance≥π/3 for cold. Complex Fourier bases e^(iνu/2) use ((1+ix)/sqrt(1+x²))^ν. Measures du=2dx/(1+x²). Dyadic x-blocks start from 0 and δ_min=1−r_hi, expand by factors 2 to exact algebraic endpoint 1/√3, mirror to negative x, refine each block into 48 equal subcells. Radius and angle dependencies enclosed with 96-bit directed interval arithmetic. Multiplying the checker integral by positive C(r)·3/(4π) restores stripped normalized Haar; factors immaterial to sign.


## Standalone verification

Extract `low.py` and `middle.py` below and run both with Python 3. Both SHA-pinned programs were independently executed from clean inputs (exit 0), and exact rational slab endpoints, upper bounds, and counts were checked separately. The endpoint inequality is purely analytic. An independent direct check at radius 1/2 is in [the earlier certificate](K5_EQUILATERAL_HALF_RADIUS_HAAR_SIGN.md).
## Exact Fourier bandlimit and 2D bounded Haar reduction for equilateral sources

Scope: fixed-shape full radial Haar mass of same signed K5 mode-one score, common physical β(D) and true phase e^(−6D) stripped. Source disk radius r∈[0,1), labels rω_i where ω_i cube roots of unity. No sign assumption in this reduction.

Normalize with upper half-plane z=x+iy after Cayley transforming original disk anchors to 0,∞,−1. At coincident placement origin represented by z, Poissons are P∞=y/2, P0=y/(2A), P5=y/B with A=|z|²,B=|z+1|². All signed rows have anchor column sums 7/2,7/2,3, so the shared coincidence normalization against projection of Haar is y^8/(2^8π A^(7/2)B^3) dxdy. The remaining right compact group angle is a uniform source orientation θ. For points rω_i, exact covariance is Pξ(g(rω_i))/Pξ(g0)=(1−r²)/[(1−rω_i barηξ)(1−rbarω_i ηξ)], with ηξ=g⁻¹ξ.

## Angular triangle and exact moments

Set α=arg z, β=arg(z+1), so 0<β<α<π. Differentiate arguments: abs Jacobian dxdy=AB/y dαdβ. Sine law gives y=sinα sinβ/sin(α−β), √A=sinβ/sin(α−β), √B=sinα/sin(α−β). Hence shared measure is exactly
    sin³α sin²β sin²(α−β)/(2^8π) dαdβ.
(The dummy angle β is not the stripped source marker β(D).)

Relative pullback directions are η0/η∞=z/bar z=e^(2iα), η5/η∞=(z+1)/bar(z+1)=e^(2iβ); common η∞ cancels under θ average. Laurent moments M(m,n) are integrals of Re e^(2i(mα+nβ)) against the above measure. Expand sin³α via (i/8)Σ_{j=0}³(−1)^j binom(3,j)e^(i(3−2j)α), and sin² terms via c_0=1/2,c_±1=−1/4. Inner Fourier integral produces exponents A=2m+3−2j+2t (odd) and B=2(n+s−t) (even). For B≠0, ∫_0^π e^(iAα)∫_0^α e^(iBβ)dβ dα is real, since Fourier integrals of odd orders A,A+B are 2i/A,2i/(A+B); multiplied by purely imaginary sin³ coefficient it vanishes in real part. For B=0 integral=iπ/A−2/A² and only the iπ/A term survives. Exact identity Σ_j(−1)^j binom(3,j)/(x+3−2j)=−48/[(x−3)(x−1)(x+1)(x+3)] gives
    M(m,n)=(3/128) Σ_{s,t∈{−1,0,1}; t=n+s} c_s c_t / [(x−3)(x−1)(x+1)(x+3)],  x=2(m+t).
All denominators nonzero. In particular M(m,n)=0 for |n|>2. Author checked exact equality against independent paired Beta moment algorithm for 81 integer pairs m,n∈[-4,4], including M(0,0)=7/15360.

## Equilateral P5 exact elimination and 2D domain

The P5 column power is one at all three sites. Consequently its factor after covariant denominators combines as [(1−r³ e^{3i(θ−arg η5)})(1−r³ e^{−3i(θ−arg η5)})]^-1. Its Fourier support in η5 angle is only multiples of 3, and the constant term is 1/(1−r^6). Uniform convergence for each compact r<1 makes Fourier term integration rigorous. The axial factors carry no relative η5 dependence, so the bandlimit removes every nonzero harmonic of P5. Thus eliminate it exactly, not by replacing a signed contribution with a positive approximation.

Equivalently after source θ average use reflection (α,β)→(π−α,π−β) to extend triangle to half square, then ∫_0^π sin²β sin²(α−β)dβ=π(2+cos2α)/8. Rotate the two axial directions to e^±iα (common phase does not affect θ average). Define F_ax(r,α,θ) as sum of original weighted-in-row signs +1/4 and −1/2 times axial-only row powers ∏ D_{i,+}^{−p_{i,+}}D_{i,−}^{−p_{i,−}}, D_{i,±}=1−2r cos(θ+2πi/3±α)+r². The exact full stripped integral becomes
    G(r)=(1−r²)^10/[4096(1−r⁶)] · ∫_0^π sin³α(2+cos2α) ⟨F_ax(r,α,θ)⟩θ dα.
No finite-boost cutoff or radial tail remains. For directed rectangles set x=cosα and t=tan(θ/2). The α→π−α symmetry is θ shift by π and axial-port swap; θ→−θ symmetry conjugates source labels and swaps axial tilts; θ has period 2π/3. Thus restrict x∈[0,1], t∈[0,1/√3], giving exactly
    G(r)=12(1−r²)^10/[4096π(1−r⁶)]∫_0^1∫_0^(1/√3) [(1−x²)(1+2x²)/(1+t²)] F_ax(r,arccos x,2atan t) dt dx.
For every compact r<1 all denominators ≥(1−r)^2, no geometric singular; this is a practical rigorous 2D integral for radius boxes.

The full Laurent-sparse rational coefficient driver in the Taylor checker may replace its Beta implementation by the exact moment formula above, or omit P5 factors entirely and multiply the result by 1/(1−r^6). Neither coefficient truncation nor numerical scans imply all-r sign. Main proof assumes equilateral source rotation symmetry; it does not remove P5 for arbitrary scalene shapes.


## Exact pointwise signed bound for small-diameter physical source shapes

New result independent of all pinned-shape finite computations: every not-all-coincident labeled physical source triple of true hyperbolic diameter D≤3/16 has strictly negative full radial Haar mass for the mode-one signed A−E term. The statement is limited to the same physical observable and common positive phase convention, not the full K5 graph.

At a placement let l_i=(1/2)log(P3_i/P0_i) and X_i=l_i−(l_j+l_k)/2, Y_i=l_j−l_k. Because all KAK placements are disk isometries and each log P is 1-Lipschitz, any |l_i−l_j|≤D. Hence |X_i|,|Y_i|≤D. The exact signed score is S_i=cosh X_i cosh Y_i−cosh(3Y_i/2). Write S_i=(cosh X_i−1)cosh Y_i−[cosh(3Y_i/2)−cosh Y_i]. The first term is ≤X_i² cosh²(D)/2 by the integral remainder for cosh; the second bracket is ≥5Y_i²/8 by its power series with positive higher coefficients. Let W_i be the full positive base and normalized marker beta for mark i. Exact cancellation of common factors gives W_i/W_j=(β_i/β_j)[(P0_j P3_j)/(P0_i P3_i)]^(1/4). Each opposite-side true length differs from another by at most D (triangle inequality), and |d logβ/dD|≤2 (same derivative proof as in physical neighborhood note). Hence W_max/W_min≤exp((5/2)D).

Set Δ²=Σ_i(l_i−mean(l))². Direct identities give Σ X_i²=(9/4)Δ² and ΣY_i²=3Δ². Therefore
    Σ_i W_i S_i ≤ (W_min/8) [9 exp((5/2)D) cosh²(D) −15] Δ².
At D=3/16, set x=15/32. Exact Taylor majorants exp(x)≤1+x+x²/2+x³/6+x⁴/(24(1−x/5)) and cosh D≤1/(1−D²/2) give exp(x)cosh²(D)≤12148271/7337261<5/3. Both functions monotone on D≥0. Thus the signed pointwise integrand is nonpositive at every placement, and is strictly negative wherever not all l_i equal.

For any pair of distinct source points there is an orientation-preserving disk isometry sending one to the origin and the other to a nonzero point on the positive real axis. Their l values then differ, which persists in an open set of placements of positive Haar measure. Absolute integrability holds by canonicalizing one source at the origin; the other radii are ≤tanh(3/32)<.1, below the prior uniform majorant's radius threshold. Canonical placement changes neither beta nor the full Haar integral by right invariance. Beta sums <1 here, e.g. J_1(m)≤J_1(0)=π/16 and D≤3/16 give 2Σβ<2. All-coincident case has X_i=Y_i=0 for every placement, identically zero, and is explicitly excluded from strict claim.

The open set includes scalene/asymmetric source triangles and all their simultaneous placements; it does not connect to the old pinned source by a proven monotone one-parameter path. Do not claim positive shape examples.

## Frozen row, measure, and exact checks

At mark i (others j,k), let d_i=1 and d_j=d_k=5/4. The actual positive base is
    W_i = β(D_i) ∏_h [(P0_h P3_h)^(d_h) P5_h],
where D_i is the true side distance opposite the mark and β(D)=e^(D/2)J_1(e^−2D)/π. For each of four A rows x,y∈{−1,1}, coefficient +1/4 and tilt vector in (i,j,k) order is (x,−x/2+y,−x/2−y); multiplied by the site coordinates l this gives xX+yY. The two E rows z∈{−1,1}, coefficient −1/2, tilt vectors (0,3z/2,−3z/2), give ±3Y/2. Thus the signed sum at each mark is exactly W_i[cosh X_i cosh Y_i−cosh(3Y_i/2)], with no replacing by unweighted quantities. In the open-conditions inequality every W_i may vary with the placement, and only its strictly positive minimum and uniform ratio are used; no assertion about its angular ordering enters.

For x=15/32 and q=3/16, the exact rational Taylor check is
    [1+x+x²/2+x³/6+x⁴/(24(1−x/5))] / (1−q²/2)^2
    =12148271/7337261 < 5/3,
since 3·12148271=36444813<36686305=5·7337261. The exp remainder follows because the ratio of consecutive terms from x⁴/4! onward is ≤x/5. The cosh geometric majorant follows from (2n)!≥2^n. Small transverse diameter does not mean coincident, and reflection/orientation choice does not enter either bound: for a distinct pair an orientation-preserving isometry sends one to the origin and the other to real 0<r<1, where l differs, irrespective of where the third sits. A generic nearby placement retains this strict inequality. The full KAK Haar measure of that open set is positive, since KAK represents the disk isometry group and the nonnegative Haar density has full support. If necessary choose a generic nearby point off the v=1 polar degeneracy before integrating.

For absolute integrability first canonicalize one point to origin, so all |a|≤tanh(D/2)<.1; then the explicit previous uniform source-majorant proof applies. In brief, at small v partition outer angles into the three arcs |tan(relative angle/2)|≤1/4 plus their complement. Cold Poisson sites are O(v), any hot site O(1/v) uniformly in inner angle. In an axial arc hot exponent total is 7/2 and cold 13/2; integrate one copy of an available hot Poisson in the outer angle (normalized integral 1/2), proving O(v^4) in angular absolute mass. On P5 arc hot total 3, cold 7, same procedure gives O(v^5); complement O(v^10). These are integrable against (1−v²)/(2v²)dv. For v bounded away from 0 all factors uniformly bounded over angular tori at fixed source. β finite and positive also at D_i=0. Absolute integrability permits right-invariance of Haar under any simultaneous orientation-preserving disk isometry of the source (the group is unimodular), and proves the signed negative answer as an ordinary absolutely convergent integral. The fixed phase is positive, invariant under simultaneous placement, and irrelevant to sign.


## Equilateral large-radius exact sign and asymptotic

Scope: G(r) is full radial Haar of same fixed-shape mode-one A−E score on regular equilateral disk-radius r; common marker beta and true phase stripped. Let δ=1−r. The bounded reduction is
    G(r)=C(r) ∫_0^π f(α) <axial-only signed rows>_θ dα,
    C(r)=(1−r²)^10/[4096(1−r⁶)], f(α)=sin³α(2+cos2α),
with θ period L=2π/3, normalized weight 1/L. This is the exact reduction in ideal-angle bandlimit note.

## Cover and local alignment

Fold two angles θ+α and θ−α modulo L to u,w∈[−π/3,π/3], i.e. their nearest source labels. In each sheet write θ+α=u+kL and θ−α=w+lL. Jac=1/2. For fixed (u,w), α=(u−w)/2+(k−l)L/2 lies in [0,π], giving exactly three consecutive integers k−l for a.e. pair, and θ mod L selects one lift per integer. One is same source nearest both (difference 0 mod3), two are distinct. Each distinct sheet has a unique zero-pair at u=w=0 and α=π/3 or2π/3. Same sheet splits across origin to α endpoints 0 orπ, not a new singularity. Other two angles at each anchor have offsets ±2π/3 from the nearest; their principal distance at least π/3, giving D_cold≥r. Denominator unit conventions D_h(u)=δ²+2r(1−cos u).

At a distinct zero-pair only one E row has p=2 at both hot sites (third mark, chosen orientation of tilts). Each of its four cold denominators tends to 3 and their total power is 3. The E coefficient is −1/2. For each leading pair set u=δx,w=δy, D_hot/δ²→1+x² etc. Uniform bound D_hot≥δ²+c u² on the chart, cold lower >0, gives DCT. Integral ∫(1+x²)^−2 dx=π/2, common angular norm 3/(2π), Jac1/2, f at both centers=9√3/16. Thus δ⁶ times total signed angular integral tends −(9√3/16)π/144. Indeed individual contribution −(1/2)·3^-3·(π/2)²·(1/2)·3/(2π)·f=−π f/288; two copies. Same-site hot total ≤5/2, other distinct rows ≤7/2, so all are negligible: for hot power p>.5, integrated denominator O(δ^(1−2p)), and when p=.5 O(log(1/δ)); full nearest-square cold lower r≥1/2 gives the product estimate with at most two logs. Single-hot strips if listed separately are O(δ^-3). Hence C(r)∼δ^9/24 yields exact
    G(r) ∼ −π√3 δ³/6144.
The derivative is equally controlled: δ|∂δ log D_angle|≤4 on r≥1/2, and at a rescaled hot coordinate x, δ∂δ log D→2/(1+x²). Thus δ times derivative of the leading integral has rescaled average multiplier −4(3/4) twice (=−6), since ∫(1+x²)^−3/∫(1+x²)^−2=3/4; cold derivatives vanish after scaling. Other rows remain negligible under δ∂δ. Differentiate the positive C(r) explicitly to obtain G'_r∼+3π√3 δ²/6144. If restoring positive physics: e^D∼3/δ², β(D)∼e^(D/2)/16, e^(−6D) then yields M(r)∼−π δ^14/23887872, M'_r∼+14π δ^13/23887872. The derivative follows also for β since d_D log β→1/2 as m=e^(-2D)→0. No claim concerning all intermediate radii.

## Explicit strict negative for every r≥99/100 (no unknown asymptotic threshold)

Take 0<δ≤1/100. In each distinct sheet split core |u|,|w|≤1/4. At core other four D≥5/2: cos(2π/3−1/4)=−cos(1/4)/2+(√3/2)sin(1/4)≤−31/64+7/32=−17/64, hence 2r(1−cos)≥(198/100)(81/64)>5/2. Globally remaining cold D≥r, giving inverse cold product loss ≤r^-7<2. In every case f≤6/5; write f=(1−s)^(3/2)(1+2s)≤(1−s)(1+2s)≤9/8 for s=cos²α. In distinct cores, |α−π/3| or |α−2π/3|≤1/4; then sin α>.7 by elementary cos/sin bounds, and f>1/2 (if sin≥.8 then sin³>.512; otherwise f≥.7³(3−2·.8²)>.5).

For |u|≤π/3, sine chord bound gives D_hot≥δ²+(9r/π²)u²≥δ²+(8/9)u² via π<22/7. Denote I_p the whole nearest interval integral; then
    I_1/2 ≤10δ^-1/2, I_1≤4δ^-1, I_3/2≤3δ^-2, I_2≤2δ^-3.
For p≥1 use whole real-line integrals with scaling sqrt(8/9); for p=.5 split at |u|=δ or asinh to get ≤2+3 log(2/δ)≤10δ^-1/2. Uniform truncated tail |u|≥1/4 has integral <60 for every such p: D^-p≤1+D^-2 and reverse-square integral over tails ≤54, interval length<3.

Each distinct sheet A row hot-power table (one oriented pair, labels arbitrary) is:
    ((3/2,2),1/2), ((2,3/2),1/2), ((1/2,1/2),1/2),
    ((3/2,1),1/4), ((1,3/2),1/4),
    ((1/2,3/2),1/4), ((3/2,1/2),1/4),
    ((1/2,1),1/4), ((1,1/2),1/4).
Weights summed when same hot pair. Thus exactly weight1 has I-product≤6δ^-5; remaining weight2 products each ≤100δ^-3. Cold core degree≥7/2 and (5/2)^(7/2)>24. Per distinct sheet positive A core ≤(6/5)/24 (6δ^-5+200δ^-3). Complement per sheet ≤(6/5)·3·2·[2·60·2δ^-3]=1728δ^-3: use union of one tail, Imax≤2δ^-3, total A weight3 and cold loss <2. Same-site sheet hot tuples are (.5,1.5),(1.5,.5),(1,1.5),(1.5,1),(.5,2),(2,.5), each weight1/2; each I product ≤20δ^-7/2 (for mixed .5,1.5 use δ≤.01), so A same-sheet ≤144δ^-7/2. Ignore all E contributions except one leading row in each distinct core.

For selected E cold product≥4^-3, since all D≤4. On |u|≤1/4, D_hot≤δ²+u², and rescaled interval reaches at least ±25, hence core I2≥(3/2)δ^-3 by π>3.1 and tail ≤2/(3*25³). E weight1/2 and f≥1/2 give negative magnitude ≥9δ^-6/1024 per core (common angular norm/Jac are suppressed from *both* signs). After multiplying δ^6, total positive upper is monotone in δ and at δ=.01 at most
    2[(6/5)/24·(6δ+200δ³)+1728δ³]+144δ^(5/2) = .010916,
versus negative lower 18/1024=.017578125. This proves strict full sign for r≥.99 analytically. The two standalone exact replays cover the intermediate radii.



## Replay `low.py`

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<96
def up(n,d):return -((-n)//d)
def Q(q):
 q=F(q);return q.numerator*B//q.denominator,up(q.numerator*B,q.denominator)
def I(a,b):return Q(a)[0],Q(b)[1]
Z=Q(0);O=Q(1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z)//B,up(max(z),B)
def sq(a):
 q=[x*x for x in a];return (0 if a[0]<=0<=a[1] else min(q)//B),up(max(q),B)
def inv(a):
 assert a[0]>0
 return B*B//a[1],up(B*B,a[0])
def sqrt(a):
 assert a[0]>=0
 p=isqrt(a[1]*B);return isqrt(a[0]*B),p+(p*p<a[1]*B)
def sc(a,q):return mul(a,Q(q))
def P(a,n):
 if n==0:return O
 if n==1:return a
 b=P(sq(a),n//2);return b if n%2==0 else mul(b,a)
def fourth(a):return sqrt(sqrt(a))
def rootpower(a,n):return mul(P(a,n//4),P(fourth(a),n%4))
def cmul(a,b):return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def at(x):
 p=sum(F((-1)**j)*x**(2*j+1)/(2*j+1) for j in range(50));q=p+x**101/101;return I(p,q)
pi=sub(sc(at(F(1,5)),16),sc(at(F(1,239)),4))
r3=sc(sqrt(Q(3)),F(1,4));src=[(Q(F(-1,2)),Z),(Q(F(1,4)),r3),(Q(F(1,4)),neg(r3))]
c45=sqrt(Q(F(1,2)));CV=[O,c45,Z,neg(c45),neg(O),neg(c45),Z,c45];SV=[Z,c45,O,c45,Z,neg(c45),neg(O),neg(c45)]
def region(Rl,Rh,nx,nt):
 rr=I(Rl,Rh);a=add(O,sq(rr));b=sc(rr,2);end=inv(sqrt(Q(3)));total=Z
 C=((O,Z),(Q(F(-1,2)),sc(sqrt(Q(3)),F(1,2))),(Q(F(-1,2)),sc(sqrt(Q(3)),F(-1,2))))
 step=sc(end,F(1,nt))
 coeff=[[0,0,8,16,18,10,2],[0,8,44,84,88,46,9],[8,44,130,210,205,104,20],[16,84,210,320,300,148,28],[18,88,205,300,270,129,24],[10,46,104,148,129,60,11],[2,9,20,28,24,26,11,2]]
 coeff[6][4]=24
 for k in range(nt):
  t=(sc(step,k)[0],sc(step,k+1)[1]); E=inv(add(O,sq(t))); T=mul(sub(O,sq(t)),E),sc(mul(t,E),2)
  cs,ss=zip(*(cmul(T,z) for z in C))
  for j in range(nx):
   x=I(F(j,nx),F(j+1,nx));s0=sqrt(sub(O,sq(x)))
   X=[];Y=[]
   lo=(1-Rh)**2; hi=(1+Rh)**2
   for c,s in zip(cs,ss):
    D=sub(a,mul(b,sub(mul(x,c),mul(s0,s))))
    H=sub(a,mul(b,add(mul(x,c),mul(s0,s))))
    X.append((max(Q(lo)[0],D[0]),min(Q(hi)[1],D[1])))
    Y.append((max(Q(lo)[0],H[0]),min(Q(hi)[1],H[1])))
   R=[mul(X[i],inv(Y[i])) for i in range(3)]
   W=[fourth(mul(X[i],Y[i])) for i in range(3)]
   common=O
   for i in range(3):
    common=mul(common,inv(mul(mul(X[i],Y[i]),W[i])))
   S=[]; G=Z
   for m in range(3):
    j0,k0=[i for i in range(3) if i!=m]
    U=fourth(mul(sq(R[m]),inv(mul(R[j0],R[k0]))))
    V=fourth(mul(R[j0],inv(R[k0])))
    cY=sc(add(sq(V),inv(sq(V))),F(1,2));p0=Z
    for l in range(5):p0=add(p0,P(V,l))
    g=sc(sub(mul(mul(sq(sub(U,O)),inv(U)),cY),mul(mul(sq(sub(V,O)),p0),inv(P(V,3)))),F(1,2))
    S.append(g);G=add(G,mul(W[m],g))
   wlo=min(w[0] for w in W);whi=max(w[1] for w in W)
   cent=Z
   for w,z in zip(W,S):cent=add(cent,mul(sub(w,(wlo,wlo)),z))
   best=None
   for i,j1,k1 in __import__('itertools').permutations(range(3)):
    if R[i][0]>R[j1][1] or R[j1][0]>R[k1][1] or R[i][0]>R[k1][1]:continue
    T0=fourth(mul(R[j1],inv(R[i])));T1=fourth(mul(R[k1],inv(R[j1])))
    if T0[1]<B or T1[1]<B:continue
    T0=(max(B,T0[0]),T0[1]);T1=(max(B,T1[0]),T1[1])
    xx=sub(T0,O); yy=sub(T1,O);xp=[P(xx,i)[0] for i in range(7)];yp=[P(yy,i)[0] for i in range(7)]
    poly=sum(coeff[ii][jj]*xp[ii]*yp[jj]//B for ii,jj in product(range(7),repeat=2))
    ub=neg(mul((poly,poly),inv(sc(mul(P(T0,3),P(T1,3)),4))))[1]
    best=ub if best is None else max(best,ub)
   assert best is not None
   G=(G[0],min(G[1],add(mul((wlo,wlo),(best,best)),cent)[1]))
   ratio=F(whi,wlo)
   if ratio<=2:
    rlo=F(max(q[0] for q in R),min(q[1] for q in R));xlo=max(F(0),(rlo-1)/(rlo+1))
    spread=sum(xlo**(2*z+1)/(2*z+1) for z in range(6))
    Neg=(spread+spread**3/6)*(spread/2+(spread/2)**3/6)
    G=(G[0],min(G[1],sc((wlo,wlo),-(1-ratio/2)*Neg)[1]))
   assert G[0]<=G[1]
   wt=mul(sub(O,sq(x)),add(O,sc(sq(x),2)))
   total=add(total,sc(mul(mul(mul(mul(common,G),E),wt),step),F(1,nx)))
 print('radius',Rl,Rh,'EX',total,'/',B,[float(F(z,B)) for z in total],flush=True)
 return total
bounds=[region(F(i,100),F(i+1,100),32,36) for i in range(1,64)]
assert len(bounds)==63 and all(z[1]<0 for z in bounds)
print('equilateral full Haar strictly negative on [1/100,16/25]')
```


## Replay `middle.py`

```python
from fractions import Fraction as F
from itertools import product
from math import isqrt
import sys
S=1<<96
def ud(n,d): return -((-n)//d)
def Q(x):
 x=F(x);return x.numerator*S//x.denominator,ud(x.numerator*S,x.denominator)
O=Q(1);Z=Q(0)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 q=[x*y for x in a for y in b];return min(q)//S,ud(max(q),S)
def sc(a,b): return mul(a,Q(b))
def sq(a):
 q=[a[0]**2,a[1]**2];return (0 if a[0]<=0<=a[1] else min(q)//S),ud(max(q),S)
def iv(a):
 assert a[0]>0,a
 return S*S//a[1],ud(S*S,a[0])
def rt(a):
 assert a[0]>=0
 j=isqrt(a[1]*S);return isqrt(a[0]*S),j+(j*j<a[1]*S)
def hp(a,e):
 t=O
 for _ in range(e//2):t=mul(t,a)
 return mul(t,rt(a)) if e%2 else t
def cp(a,b):
 return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def ca(a,b):return add(a[0],b[0]),add(a[1],b[1])
def cb(a):return a[0],neg(a[1])
one=(O,Z);zero=(Z,Z)
rs=rt(Q(3));ed=iv(rs); cs=[O,Q(F(-1,2)),Q(F(-1,2))]; sn=[Z,sc(rs,F(1,2)),sc(rs,F(-1,2))]
phase=(Q(F(1,2)),sc(rs,F(1,2)))
phaseP=[one]
for _ in range(10):phaseP.append(cp(phaseP[-1],phase))
wgt=[F(1),F(-1,8),F(-1,8)]
def rows():
 out=[]
 for i in range(3):
  j,k=[l for l in range(3) if l!=i]
  a=[5]*3;a[i]=4
  for raw,c in [((2*x,-x+2*y,-x-2*y),F(1,4)) for x,y in product((-1,1),repeat=2)]+[((0,3*z,-3*z),F(-1,2)) for z in (-1,1)]:
   b=[0]*3;b[i],b[j],b[k]=raw
   plus=tuple((a0+b0)//2 for a0,b0 in zip(a,b));minus=tuple((a0-b0)//2 for a0,b0 in zip(a,b))
   out.append((plus,minus,c))
 return out
rows0=rows()
def shift(v,k):return tuple(v[(j+k)%3] for j in range(3))
profiles=list(set([a for a,b,c in rows0]+[shift(b,k) for a,b,c in rows0 for k in range(3)]))
def fn(lo,hi,n):
 R=(Q(lo)[0],Q(hi)[1]);delta=F(1)-hi
 cuts=[Z];q=delta
 while q<F(ed[0],S):cuts.append(Q(q));q*=2
 cuts.append(ed)
 cut=[neg(x) for x in cuts[::-1]]+cuts[1:]
 total={P:[zero,zero,zero] for P in profiles}; blocks=[]
 for a,b in zip(cut,cut[1:]):
  for j in range(n):
   ll=add(a,sc(sub(b,a),F(j,n)));rr=add(a,sc(sub(b,a),F(j+1,n)));x=(ll[0],rr[1]); dx=sc(sub(b,a),F(1,n));x2=sq(x);invD=iv(add(O,x2))
   wt=mul(sc(dx,2),invD);cos=mul(sub(O,x2),invD);sin=mul(sc(x,2),invD)
   d=[mul(add(sq(sub(O,R)),mul(sq(add(O,R)),x2)),invD)]
   for k in (1,2):
    t=sub(add(O,sq(R)),sc(mul(R,sub(mul(cs[k],cos),mul(sn[k],sin))),2))
    d.append((max(t[0],Q(lo)[0]),t[1]))
   ps=[[hp(iv(z),j0) for j0 in range(5)] for z in d]
   co=rt(invD);e=(co,mul(x,co))
   e2=cp(e,e);e3=cp(e2,e);e5=cp(e3,e2);ez=(e,e3,e5)
   box={}
   for P in profiles:
    f=mul(mul(mul(ps[0][P[0]],ps[1][P[1]]),ps[2][P[2]]),wt)
    t=[(mul(f,z[0]),mul(f,z[1])) for z in ez]
    box[P]=(t,f)
    total[P]=[ca(x0,y0) for x0,y0 in zip(total[P],t)]
   blocks.append((dx,box))
 # Orthogonal angular sheets with distinct nearest vertices
 ans=[]
 for k in (1,2):
  s=Z
  for plus,minus,c in rows0:
   minus=shift(minus,k);q=Z
   for l in range(3):
    z=cp(phaseP[k*(2*l+1)],cp(total[plus][l],cb(total[minus][l])))
    q=add(q,sc(z[1],wgt[l]))
   s=add(s,sc(q,c))
  ans.append(s)
 # Same-vertex sheet. Tilt negation allows factor two on the cross-cell
 # triangle u>w; the opposite triangle is exactly equal after the row sum.
 hold={P:[zero,zero,zero] for P in profiles}
 tot=Z
 for dx,box in blocks:
  t=Z
  for a,b,c in rows0:
   q=Z
   for j in range(3):q=add(q,sc(cp(box[a][0][j],cb(hold[b][j]))[1],wgt[j]))
   # Bound this row on the diagonal whole cell square (not doubled below).
   ep=sc(mul(mul(mul(dx,sq(dx)),box[a][1]),box[b][1]),3)[1]
   t=add(t,add(sc(q,2*c),sc((0,ep),c)))
  tot=add(tot,t)
  for P in profiles:hold[P]=[ca(x,z) for x,z in zip(hold[P],box[P][0])]
 ans.append(tot)
 S0=add(add(ans[0],ans[1]),ans[2])
 print(lo,hi,S0,[float(F(t,S)) for t in S0],flush=True)
 return S0
out=[]
for j in range(128,198):
 q=fn(F(j,200),F(j+1,200),48);assert q[1]<0,(j,q)
 out.append(q)
assert len(out)==70
print('MIDDLE ALL PASS',max(q[1] for q in out),S)
```