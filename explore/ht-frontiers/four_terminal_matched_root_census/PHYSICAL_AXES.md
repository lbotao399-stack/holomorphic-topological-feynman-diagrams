# Corner axes: exact b=1 sign and profiles, t=1 positive root correction
These are two distinct boundary paths of the pinned angular amplitude. At b=1 with 0<t<1, the exact limiting angular gauge has no real zeros and is strictly negative at every finite real phase. At t=1 with b>1 approaching 1, the physical limiting argument gives one simple positive root with explicit first position shift. The common b=t=1 raw angular amplitude is degenerate (its finite phase limit is zero); no root multiplicity is assigned at this two-parameter corner, and the b=1 angular normalization is not equated to a possibly singular raw density gauge.

## b=1 exact angular reduction and uniform negative-half profile
Write v=1−2k>0. At z=1 pinned U_j=0 for j≥1 and U0=−6(1+v)^2 v² x²[1−(1−v)x]. Thus
H(ξ)=−6(1+v)^2 v²/π ∫₀¹ x^(3/2) F_ξ(x)/√[(1−x)(1−(1−v)x)] dx,
F_ξ(x)=∫₀¹ exp(ξxs) ds>0.
Strict sign is automatic for every finite real phase and every v in the physical b=1 boundary range. For S≥0, put R(x)=F_(−S)(x)/F_(−S)(1), with F_(−S)(1)=(1−e^−S)/S and value 1 at S=0. Uniformly all S, 1≤R(x)≤1/x (use exact formula and monotonicity of F). Hence x^(3/2)R−1=O(1−x) uniformly. Separate the scalar y=1−x integral ∫₀¹ [y(v+(1−v)y)]^−1/2 dy = 2(1−v)^−1/2 asinh √[(1−v)/v] =log(4/v)+O(v log(1/v)). In the remaining regularized integral replacing its kernel by 1/y costs O(v log(1/v)) uniformly, by splitting y at v and the O(y) numerator difference. Thus
H(−S)=−6(1+v)^2 v² F_(−S)(1)/π · [log(4/v)+K_match(−S)+O(v log(1/v))]
uniformly on the entire negative half axis S≥0. Here K_match is the same finite-part function as in the earlier matched corner note, defined directly by ∫(x^(3/2)R−1)/(1−x).

## b=1 positive scaled Bessel profile
For ξ=σ/v with σ in a fixed compact positive set, set x=1−v u and xs=1−v w in G=e^−ξH. The angular denominator cancels the wedge Jacobian v^(3/2); the U0 factor cancels one (1+(1−v)u) denominator and leaves, after division by v³, the limiting integrand −6e^−σw/[π√u√(1+u)]. Exponential moments justify O(v) error and first σ derivative uniformly on each such compact (use x≥1/2, and exponentially small remainder elsewhere). Integrating w≥u gives
G(σ/v)/v³ → −6/(πσ) ∫₀∞ e^−σu/√[u(1+u)] du = −6 e^(σ/2) K_0(σ/2)/(πσ).
Define K_0(s)=∫₀∞e^−s cosh w dw; the last equality follows by u=(cosh w−1)/2. This profile is strictly negative, not the t=1,b→1 sign-changing J profile.

## t=1,b→1 physical root and constant displacement
At k=1/2 and δ→0 the t=1 density theorem gives exactly one actual real root. In the compact scaled angular expansion this is the simple positive η=0 limiting root r0 (in (1/5,1)), where the paired moment equation is r+2(r−1)h=0 with a=1/2. Its Bessel characterization is
(2−r0) K_0(r0/4)=r0 K_1(r0/4),
K_1(s)=∫₀∞ exp(−s cosh w) cosh w dw.
Indeed A(a,r)=∫₀∞e^−ru/[√u√(u+a)]du=e^(ar/2)K_0(ar/2), m0=−2∂a A=r e^(ar/2)(K_1−K_0), m1=A−a m0, and the root equation at a=1/2 is m0=2(1−r)A. Simplicity/uniqueness follows from the earlier limiting monotone moment proof, not from an unproved special-function inequality.

The compact wedge first correction formula remains valid at the exact η=0 angular parameter. Its reduced moment expression simplifies identically to c(0)=−(r0+1)/2 (checked below by exact substitution into the pinned recurrence), so the actual phase is
ξ_old = r0/δ −(r0+1)/2+O(δ).
Here physical identification of the zero uses the separate t=1 density theorem and the positive gauge ratio continued at fixed b>1, not an identification of raw gauges at b=1.


The [separate direct normalization audit and second shift](AXIS_NORMALIZERS_AND_SECOND_SHIFT.md) distinguishes the normalized \(b=1\) limit from the density-gauge statement. Replay with `python check_physical_axes.py scaled_u.json` and the [pinned angular source](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c3bc9761359b736c4e93f2a3f1509096dec08d74/certificates/ht-four-terminal-global-to-seven-tenths/inputs/scaled_u.json).
