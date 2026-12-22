# Actual equilateral N4 restored branch and open neighborhood (correct gauge)

We work with the exact N4 scalar cut as derived from the original signed Wick polynomials and the Euclidean Stieltjes jump. The direct chord, discontinuity convention and height factor remain distinct. Let h=σ, ε=1+h, D=1+hq, and M=∫∏t_i^−1/2 dt=2π. The full shape normalization is not inferred from a gauge fit.

## Exact connection to the Dir-half moment

Let G= E_Dir(1/2,1/2,1/2)[D^−1/2], and I_r similarly with exponent r. On the equilateral triangle q=3(t₁t₂+t₂t₃+t₃t₁). The physical weight W=t₁t₂∏t_i^−1/2 symmetrizes to (q/9)∏t_i^−1/2 under any function of q. Thus the exact N4 cut, in the scalar normalization of the even rational recurrence, is
C₄=Γ(3/2)M/(36h) [−G+(10+9ε)I_(3/2)−(9+24ε)I_(5/2)+15ε I_(7/2)].
This follows by multiplying the original exact kernel Γ(3/2)/4*[9D^-5/2−D^-3/2−15εD^-7/2+9εD^-5/2] by q/9=(D−1)/(9h); it is not the earlier unrelated rational C row. With θ=h∂h, I_(r+1)=(1+θ/r)I_r follows by differentiating under the integral. Consequently the analytic constant at h=−1 uses the derivative row 16G′−12G″ multiplied by Γ(3/2)M/(36h): evaluate −G+10I_(3/2)−9I_(5/2)=−4θG−12θ²G there. Only the analytic local sector of G can contribute to this constant.

For an independent analytic identification of G, write s=e₂,p=e₃, M_n=E s^n, P_n=E p s^n, Q_n=E p² s^n. Dirichlet integration of the Wright–Fisher operator ∑ t_i(δ_ij−t_j)∂ij+∑(1/2−3t_i/2)∂i gives
3(n−1)P_(n−2)=(4n+1)M_n−nM_(n−1),
0=n(n+4)P_(n−1)−(4n²+13n+21/2)P_n+3n(n−1)Q_(n−2)+M_(n+1)/2.
For direct checks, Ls=1−5s, Lp=s/2−21p/2, Γ(s,s)=s−4s²+3p, Γ(s,p)=2p−6sp. The divergence form of this generator gives zero average on polynomials; normal flux tends to zero at coordinate faces since t_i times the weight is O(t_i^1/2). On the sorted simplex the (s,p) density is proportional to p^−1/2 Δ^−1/2, Δ=s²−4s³−4p+18sp−27p², by the Vandermonde Jacobian. Differentiate pΔ times this density in p at fixed s; this primitive vanishes at endpoints where p=0 or Δ=0. Hence
81Q_n=M_(n+2)−4M_(n+3)−8P_n+36P_(n+1).
Eliminating P,Q yields a four-term recursion with nonzero leading M_(n+2) coefficient for n≥2. The exact short arithmetic replay below verifies that the candidate three-term recurrence implies this four-term recursion and matches the first four moments. After clearing 162(n+1), the two cross-product identities in n have degree ≤13 (W coefficients degree ≤3 and U degree ≤5), so testing n=2,…,20 proves them identically. The outer coefficients used to combine the U rows are nonzero for these ranges: U(n+2)[0] comes from 32v³−2v at v=n+2, and U(n+1)[2] from 72v²+66v+18 at v=n−1.

With g_n=(-3)^n(1/2)_n M_n/n!, the resulting θ operator has rows θ⁰ through θ³:
[(9/8)h+(9/4)h², −1/4+(23/4)h+(33/4)h², (21/2)h+9h², 4+7h+3h²].
It is the symmetric square of u″+a u′+b u=0 with a=(12h²+21h+8)/[2h(h+1)(3h+4)], b=(9h²+9h−1)/[16h²(h+1)(3h+4)]. Direct substitution with t=−27h(h+1)²/4 in the Gauss equation for parameters 1/24,5/24;3/4, followed by u=h^−1/8Y(t), gives these a,b (use pullback coefficient P_t t′−t″/t′, Q_t (t′)², where P_t=[3/4−(5/4)t]/[t(1−t)], Q_t=−5/[576t(1−t)]). The analytic solution with value 1 is unique by the indicial roots 0,±1/4. Thus G=(1+h)^1/2 F(1/24,5/24;3/4;t) F(7/24,11/24;5/4;t) exactly.

## Connection coefficient and strict actual-gauge sign

Use the exact Gauss connection for the moment G, not a gauge relation for the physical cut. On h∈(−1/3,0), G=A y₀y₁, A=(−27h/4)^−1/4, y₀=F₀(t), y₁=t^1/4 F₁(t). The factorization 1−t=(3h+1)²(3h+4)/4 induces an exact sign reversal of the local square-root Gauss solution at the double tangency. Let (a_i,b_i) be the two connection rows y_i=a_i R+b_i S. The exact Gauss coefficients have a_i>0 and b_i<0:
a₀=Γ(3/4)Γ(1/2)/[Γ(17/24)Γ(13/24)], b₀=Γ(3/4)Γ(−1/2)/[Γ(1/24)Γ(5/24)];
a₁=Γ(5/4)Γ(1/2)/[Γ(23/24)Γ(19/24)], b₁=Γ(5/4)Γ(−1/2)/[Γ(7/24)Γ(11/24)].
The t^(1/4) factor of y₁ is analytic and equals one at t=1, so it changes neither leading connection coefficient. The determinant Δ=a₀b₁−a₁b₀ is nonzero since these are two bases of the same rank-two equation. The transfer matrix is [[m,n],[p,−m]], with m=(a₀b₁+a₁b₀)/Δ, n=−2a₀b₀/Δ and p=2a₁b₁/Δ. In particular m and n are nonzero, np<0 and mn<0.

Consequently the analytic sector at h=−1 is A[mp y₀²−mn y₁²], with n,p of opposite sign and mn<0. Set c=√27/2. On the two analytic summands A y₀², A y₁², the row 16∂h−12∂h² evaluates to −(7/2)A and 22c A, respectively. Indeed A y₀² has first and second relative derivatives 1/4 and 5/8 (t″=27/2 at this point and ∂t y₀²=5/216 at t=0), while A y₁²=A(−1)c ε(1−ε)^(1/4)(1+O(ε²)). The tested derivative row on G is therefore A m[−(7/2)p−22c n].

Its vanishing would require |p/n|=(22/7)√27, i.e. (Γ(1/4)/Γ(3/4))⁴=528/7 by duplication and triplication. The actual ratio is strictly greater. For a one-sided rational enclosure, represent the gamma ratio by 4∫₀¹(1−u⁴)^−1/2 du/√π. Set P=2^80, a=P,S=0; for j=0,…,4095 add floor(a/(4j+1)) to S, then replace a by floor(a(2j+1)/(2j+2)). This gives S=1579607756377904538739470 and S/P>13066/10000 as an exact lower bound on the positive series. Finally 256(13066/10000)^4/(22/7)^2>528/7 exactly and π<22/7. Thus the derivative row is strictly negative (mn<0), and the actual scalar cut's analytic constant is strictly positive because h=−1 in its exterior factor. The restored nonanalytic ε^1/2 term is genuinely nonzero.

## Openness in both independent pin angles

The normalized analytic constant for any N4 nonantipodal interior triangle is Γ(3/2)/4 times [9 FP∫ f(T)T^−5/2 dT−FP∫ f(T)T^−3/2 dT], by the exact original kernel; channels with a factor ε do not contribute to the analytic constant. Fix a small disk about 0 strictly inside the triangle and inside all nearby triangles. Inside this disk the radial average f(T) depends analytically jointly on angle parameters and T. Subtracting f(0)+Tf′(0) makes both finite-part terms convergent, and reinstating the elementary primitives on the fixed disk is analytic. Outside the disk fan the triangle along its three oriented edges from the origin. Parameterize each sector by Z=s V_j(t), V_j the affine edge interpolation, r₀/|V_j(t)|≤s≤1. Substitute s=s₀+(1−s₀)u to obtain a fixed square. Each barycentric coordinate is (1−s) times a positive origin share plus s times a fixed nonnegative edge coordinate; its ratio to the reference shape is uniformly analytic and uniformly near one away from fixed endpoint zeros, by the same positive-sum comparison. The reference Dirichlet weight dominates integrably, and T is bounded away from zero. Thus the outer integral is analytic in both angle parameters. Positivity at the equilateral center extends to a full-dimensional open neighborhood. Modulo rotation, each fixed ordering of triangles enclosing origin is the connected convex gap domain 0<g_i<π, ∑g_i=2π. Analytic nontriviality then gives dense open nonvanishing and a zero set of measure zero in that chamber, not a quantitative radius or a full global nonvanishing claim.


Replay the exact moment recurrence and rational connection bound with `node check_equilateral_actual_restored.cjs`.
