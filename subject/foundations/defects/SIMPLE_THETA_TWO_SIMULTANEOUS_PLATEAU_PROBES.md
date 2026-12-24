# Two simultaneous theta probe types suffice with a plateau calibrator

Use the same fixed named rank-six theta graph, sources and physical labels as SIMPLE_RANK6_TWO_BROAD_THETA_SHARP_PROBE.md, with hol-passive broad sites, annular shared marker (F(|x|/A)) supported in (0<\eta<|x|/A<\rho<1), and known terminal Gaussian (L_A=\ell A) chosen so the established old coefficient O(|x|/L_A)>0 on the annulus. There are two independently unknown bounded real even continuous broad profiles h,g, with (0\le h,g\le1) and exact origin normalization (h(0)=g(0)=1/2). Fix an exponent (0<p<1); require g to be Hölder of exponent p at zero. If h also has that regularity, both recovery steps are stable in the same weighted sup norm; only continuity at zero is needed for exact h recovery.

Two full anchor-scan measurement types (not two scalar samples) suffice. Both include both unknowns, with calibrated mixing and complement allowed. No physical labels or source signs are changed.

## A plateau kills exactly the inconvenient singleton pair

Let the known reference (q_A=p_A\) be even, half-height constant (1/2) on (|x|\le A), linearly decreasing to zero on (A<|x|<2A), and zero beyond. Its **own** two singleton faces contribute zero when it is used at either broad vertex, since (p_A(A)-p_A(x)=0) on the shared marker support. When it is the **still-uncollapsed** broad ear in the other site's singleton pair, its passive erfc integral has strict sign: its Stieltjes derivative is supported on thresholds beyond A, where for x in the annulus and either ear image (D_\tau(w)<D_\tau(-w)) at positive (w>A). Thus (K_A(h,p_A)) and (K_A(q_A,g)) are, each up to a separately calibrated nonzero oriented scalar, pure difference operators
$$
 c\left[g(A)-\int g(A s)dP(s)\right],
\]
with P a fixed positive probability supported on (s\in[\eta,\rho]\subset(0,1)). For the first channel replace g by h. This is not merely their high-frequency asymptotic: the entire potentially noncausal passive-unknown term is exactly absent. Also (K_A(q_A,p_A)=0) since both singleton differences then vanish. An exact one-run signed calibration of c uses a known unknown-slot ramp zero for (|x|\le\rho A) and one at (|x|=A): the reference's own singleton pair remains identically zero. This supersedes the narrowing-bump calibration needed for a non-plateau reference.

## Two actual mixed types and their exact algebra

For a known small (arepsilon>0) set
$$
 H_\varepsilon=(q_A+\varepsilon h)/(1+\varepsilon),\qquad
 G_+=(p_A+g)/2,\qquad G_-=(p_A+1-g)/2 .
$$
Each is an admissible bounded even profile in [0,1], and all three have value exactly 1/2 at zero. Measure (Y_+(A)=K_A(H_\varepsilon,G_+)) and (Y_-(A)=K_A(H_\varepsilon,G_-)). Exact bilinearity and the passive constant-null equations give
$$
 Y_++Y_- =\frac{\varepsilon}{1+\varepsilon}K_A(h,p_A),\qquad
 (1+\varepsilon)(Y_+-Y_-)=K_A(q_A,g)+\varepsilon K_A(h,g).
$$
The first reconstructs h: after removing the known c, the pure difference operator has exact causal inverse \(\sum_{j\ge0}P^j(h-P h)=h(A)-h(0)\), because every scale factor is at most ρ<1. The normalization supplies h(0). The second equation now has **known h** in a controlled linear perturbation of the pure plateau operator for unknown g. It cannot generally be reduced by pretending the nonstationary K(h,g) is a scalar log convolution.

## Explicit contraction estimate for the second step

Write (|f|_p=\sup_{A>0}|f(A)|/A^p\) on functions centered to be zero at 0, with continuity there. Every bounded g Hölder-p at zero is in this weighted Banach space after centering. A probability average over (s\le\rho) has norm at most ρ^p, so the plateau operator (B_0 g=K_A(q_A,g)) has inverse norm at most \(1/(|c|(1-\rho^p))\). The formulas for grounded kernels extend linearly to the entire weighted space by their absolute p moments (no physical unbounded test is required).

For a quantitative bound put
$$
 W=\int_{-\rho}^{\rho}|F(|s|)O(|s|/\ell)|ds,\quad
 D_0=\frac1{2(1-\rho^2)},\quad
 D_p=D_0\left[1+c_pB(1-p/2,2+p/2)(1+\rho)^p\Gamma(1-p/2)\right],
 \quad c_p=2^{1-p}\Gamma((p+1)/2)/\sqrt\pi .
$$
At dimensionless A=1, the already normalized passive high quotient kernel \(\Theta_z(x)\) for the uncollapsed broad profile z has absolute bound \(D_0\|z\|_\infty\) on (|x|\le\rho\): use total variation ≤2 of each erfc derivative, the integral over its positive total conductance ≤1/8, and the pair Gaussian mass π/4 with the original 1/π factor. For a g slot controlled by (|g-g(0)|_p), its absolute weighted density bound is (D_p|g-g(0)|_p). Indeed each erfc derivative has p moment ≤\(2+c_p s^{p/2}\) when its total time is s: outside the endpoint interval write distance d, use \(|w|^p\le 1+d^p\) and bound by its two Gaussian integrals with exponent −4d²/s. At fixed q,w_0, integrating the extra s^(p/2) against the positive Schwinger pair density gives \(ef(e+f)^{-2-p/2}B(1-p/2,2+p/2)\). Bound (ef/(e+f)^2\le1/4\), and its remaining positive quadrant Gaussian moment of \((q^2+w_0^2)^{-p/2}\) is \(\pi\Gamma(1-p/2)/4\). All these bounds preserve the explicit original normalization and apply to either broad slot.

Since the full theta integral is the sum of its two singleton-pair products, \(|h(A)-h(As)|\le1\) and \(|g(A)-g(As)|\le2 A^p\|g-g(0)|_p\), scaling gives
$$
 \|K(h,g)\|_p \le W(D_p+2D_0)\,\|g-g(0)\|_p.
$$
Thus choose (arepsilon\le |c|(1-\rho^p)/(2W(D_p+2D_0))). Then (\|\varepsilon B_0^{-1}K(h,\cdot)\|\le1/2\) and the second equation uniquely and stably recovers centered g by a convergent Neumann inverse in this weighted space. This works for every admissible h, not just monotone h. Known g(0) fixes its constant.

## An explicit positive epsilon without a throughput calibration

For the half-height plateau/linear taper, define (d_\rho=(1-\rho)^7 e^{-33}/186624). The normalized quotient (|\Theta_{q_A}|\) after scaling A=1 is at least (d_\rho) on the annulus. Restrict the two Gaussian residual coordinates and the passive total time each to [1,2], and the positive threshold to [1,3/2]. For each physical image, (D_\tau(-w)-D_\tau(w)\ge2(1-\rho)) and both scaled erfc arguments are at most 5. Thus the erfc difference is at least ((1-\rho)e^{-25}); the negative plateau slope and threshold length supply a factor 1/4. The product of fractions αβγ is at least ((1-\rho)^6/(32\cdot9^3)), because the two pair conductances are each ≥1/4, the passive ≥1/2, and their total ≤9/(1−ρ)². The normalized pair determinant gives (4\alpha\beta\gamma/[(1-x^2)s]\ge2\alpha\beta\gamma). Keep just one image, (1/\pi>1/4), Gaussian at least e^(−8), and three unit-length integration intervals. The resulting constant is exactly the stated lower d_ρ. Therefore (|c|\ge W d_\rho\), and one may take
$$
 0<\varepsilon\le \frac{d_\rho(1-\rho^p)}{2(D_p+2D_0)}.
$$
This is a conservative but explicit fixed dimensionless mixing strength, unrelated to the unknown profiles. Practical epsilon can be much larger if an actual calibrated c and tighter operator bound are used. The use of independently mixable and complementable profiles is essential; this does not contradict the reciprocal-affine blind non-uniqueness when only unmodified simultaneous frames are available.

Replay check_theta_two_probe_plateau_reconstruction.py checks the exact normalized algebra, plateau zero, positive-box denominator, and fractional moment constant. It is not a numerical claim about an unknown coarea period.
