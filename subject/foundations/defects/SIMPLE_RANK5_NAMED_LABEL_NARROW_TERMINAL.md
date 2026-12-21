# One individual rank-five physical label is nonzero by narrowing the second active terminal

Use the simple sourced one-ear graph of SIMPLE_SOURCED_SINGLE_EAR_FINITE_WIDTH_SIGNED_PROJECTION.md. Keep its real root A>0, exterior (ru,u0,r0)=(N,N,D), ear N,N, hol terminal sources λ0=−3/2, λ1=1/2, λ_s=1, λ2=λ3=0 and exterior quotient source 1. Fix the **single actual physical core label (D,D,N,D,D,N)** in edge order (01,02,03,12,13,23); there is no average over labels in this theorem. Use shared x0 marker f0=tent_δ for any fixed 0<δ<A, exterior broad g=tent_A, and constant profiles at old passive vertices 2,3 and s. At the other active old terminal 1 use the even continuous nonconstant Gaussian exp[−(x1/L)^2]. Let K(L) be the normalized complete physical inward lower chain after joint cutoff removal at each finite L.

There exists a strictly positive scalar C independent of L, A and δ such that
$$
 |K(L)| =\frac{C}{2A}\,L\log(A/L)+o\big(L\log(A/L)\big),\qquad L\downarrow0.
$$
In particular this single fully named physical label gives a nonzero actual finite-width amplitude for all sufficiently small L>0. No explicit threshold or closed value of C is claimed. The coefficient C is the signed active-plus-mixed coarea computed below, with fixed common sign; this is an exact named noncancellation, unlike the earlier two-label projection. The proof uses a second real marker width, so it does not claim to decide an individual original constant-nonshared-profile value.

## Reduce the actual full lower chain to its old conditional half-space

The proper-prefix arguments of the sourced single-ear theorem are unchanged by inserting the extra bounded real profile at old endpoint 1. Exterior low chains are the two singleton facets only, after the supported/radial exclusions. The full old collision remains killed by reversing the odd number five of real normal coordinates with eight real rows; all old bounded profiles are even. Both opposite singleton signs are the established physical exterior chord sign χ_(r0)=−1; the same-image pair is zero. Hence, up to one fixed orientation sign,
$$
 K(L)=\frac{\epsilon}{4A}\int_{-\delta}^\delta f_0(x)[g(A)-g(x)] O(|x|/L)\,dx .
$$
Here O(R) is the old block conditional coefficient at fixed x0, with the Gaussian at old terminal 1. Use its projective half-space transform x_i=x0 y_i/y0. Since the old full projective coefficient has opposite positive and negative articulation half-spaces (odd five real coordinates, eight real rows), the fixed-x coefficient is exactly the sign(x0)-marked old full projective integral, up to the common orientation, with factor exp[−R²(y1/y0)^2]. The one extra real time slot at fixed x gives ×2, already matching the positive-half versus sign-marked-full relation. The computational sign mark is not a physical non-even profile. The profile ratio and sign mark are invariant under positive Schwinger dilations.

The old passive ear rotation and sourced split still work: the new Gaussian depends only on the old endpoints and has no passive ear-normal dependence. The split source factor remains (5/4) from γ=1 and ∫(1/2+α)^3, and the old effective ear attenuation, relative to old core alone, is G⁴/(G+c)^4 with G the ordinary old terminal conductance and c the added ear conductance. Represent this attenuation by an auxiliary λ-Gamma integral, and integrate the real ear heat factor as in the two-ear proof:
$$
 \frac1{\sqrt\pi}\int_0^\infty c^{-1/2}q e^{-c(q^2+\lambda)}dc
     =f_\lambda(q)=q/\sqrt{\lambda+q^2}.
$$
Choose p=λG, so auxiliary probability density is p³ e^(−p)/6, independent of all old parameters; λ=p/G. Under positive common Schwinger scale the ratio inside f is unchanged (q² in the numerator here means the dimensional squared endpoint residual, and λ scales like it). The remaining measure is therefore exactly the old six-edge core signed projective measure times the bounded multiplier sign(y0)[f_λ(q_direct)+f_λ(q_reflected)], the Gaussian ratio marker, and the common split factor. Absolute integration is legitimate even before the auxiliary integration because the integral of each absolute ear heat contribution is at most its unmarked core absolute density, after integrating c by the same nonnegative Laplace formula.

## Actual second coarea with dominated cutoff rays

The log-free K4 coarea theorem of K4_GAUSSIAN_WIDTH_COAREA_TAIL.md applies after interchanging the coordinate names: use denominator **old vertex 1**, numerator |old vertex 0| in U=|y0/y1|. Its proof uses only signed rank, the earliest pivot where the denominator's component becomes unbalanced, and the full oriented wedge vanishing to first order at the exceptional triangle face. It is valid for every coordinate choice and remains dominated under a bounded scalar multiplier. At each fixed positive ratio vector and p>0, our multiplier is continuous in the transverse direction to y1=0 away from y0=0; the exceptional intersection y1=y0=0 is null in the coarea slice because two distinct physical coordinate rows are independent. Thus the same conditional tail limit holds for this multiplier, with the p-Gamma integration additionally dominated by its finite positive mass.

For clarity, if μ is this boundedly weighted **full real** signed measure, then μ(U>T)=O(1/T) in total variation and T μ(U>T) tends to twice the signed ordinary coarea of \(|y0|\) on y1=0, with the standard normal Jacobian. Applying layer cake to exp[−(R/U)^2] gives
$$
 R\int e^{-(R/U)^2}d\mu
 =\int_0^\infty 2v e^{-v^2}\,R\mu(U>R/v)\,dv .
$$
The dominated limit is sqrt(π) times that single transverse coarea (the two sides and ∫2v²e^(−v²)dv=√π/2 combine). This proves the exact second coarea with the finite total variation needed for all sign claims. In particular O(R)=O(1/R) for R large and is bounded on bounded R.

## Individual physical sign on the coarea

The physical tree-gauge passive-swap reduction still holds: only the old Gaussian at active terminal 1 was added, so 2↔3 preserves it and all sources and ear variables. The all-direct core wedge is translation-null once the ear's exclusive effective-time slot is removed, even with scalar profiles. The all-negative and lone-passive23 channels vanish by passive swap; the two old remaining opposing-sign characters cancel for α=β=−1; the two native reflected 12 and 13 orbit contributions agree. Thus the chosen actual label is exactly \(O(R)=E(R)-2J_{12}(R)\) in the common gauge, where E is the reference tree-gauge (−−+) coefficient, and J12 is the native 12-reflected channel (direct old star), both including the full NN ear sum.

Fix common native orientation in which the ordinary old lone-01 reflected active reference unmarked period is positive. In this native E, at y1=0 the two effective ear residuals both equal −y0. Thus sign(y0)[f(q_direct)+f(q_reflected)] is strictly negative outside y0=0, and the additional coarea weight |y0| is positive. The conditional raw old E determinant has positive Wick sign at every real endpoint because its two passive linear factors have zero conditional means and fixed strictly signed covariance. The native E coarea is strictly negative. Switching old vertex 1 to the direct tree gauge contributes − on the old core orientation, leaves the even Gaussian ratio unchanged and just permutes the two ear back signs of their NN sum. Therefore the **tree-gauge E coarea is strictly positive**.

For native J12 map original old vertices 1→0, 2→1, 0→2, 3→3, keeping the mapped ear orientation 2→s→0. The reflected row becomes 01 in the canonical mixed core. The core vertex permutation and reorientation have the same sign as in the ordinary K4 comparison, since the only reversed core edges are direct. Its active ordinary source becomes (+1,0,−1,0) after extracting the positive split load, namely the negative of the canonical native mixed source (-1,0,+1,0). The latter has conditional centered positive scalar \(a v^2/(2K)(1-8aec x^2/K)\) before its raw −2u factor, where x=native x0, y=native x2 and K=(a+d+e)(c+e+f)−e². This elementary Schur formula is in the sourced two-ear witness and applies independently of the ear count. The coarea pins **x=0**, because original old terminal1 mapped to native 0. Thus the negative-prone bracket is identically 1. The source reversal supplies precisely the minus from the old cubic, giving positive raw Gaussian contraction at this pin. Both mapped ear residuals are now −y, while the computational sign mark and |y|-weight use old terminal0=mapped y. They therefore supply a strictly negative signed scalar outside y=0. This proves the **native J12 coarea strictly negative**. The sum E−2J12 is then strictly positive on its signed coarea, with no subtraction ambiguity. Let C denote this positive coefficient including sqrt(π) and source/ear normalization, so \(R O(R)\to C>0\).

Finally put w(x)=f0(x)[g(A)−g(x)] on [0,δ], continuous with w(0)=−1. By O(t)=C/t+o(1/t) and boundedness,
$$
 \int_0^\delta w(x)O(x/L)dx
 =\big[w(0) C+o(1)\big]L\log(A/L).
$$
To verify, substitute t=x/L, isolate a fixed large t lower limit, and use continuity of w uniformly on x<η; x≥η has O(L) contribution at every fixed η>0. The t≤const contribution is O(L), and letting η↓0 gives the coefficient. The physical exterior factor supplies 1/(4A), and the two equal x halves supply ×2. This proves the named finite-width asymptotic and strict nonvanishing. No cancellation of an unknown mixed time period or positivity assumption for its old finite-width all-constant version is needed.
