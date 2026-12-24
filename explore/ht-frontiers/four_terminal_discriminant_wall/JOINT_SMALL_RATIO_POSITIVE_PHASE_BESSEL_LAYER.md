# Exact positive-phase Bessel layer in the joint small-ratio approach to collision

The corrected normalized four-terminal source has an explicit **positive phase** limit as b=1+h↓1, t=1−λh, and ξ=X/h with λ≥0 and X>0 fixed. This is distinct from the negative/moderate phase layers and from the analytic t=1 branch. For λ>0 the pins are physical and separated for small h. All statements at λ=0 refer only to the analytic normalized collision fiber.

## Uniform analytic limit

In the usual regularly normalized F_s, write its positive phase gauge G_s=e^(−ξ)F_s and use the corrected four U_j in the arcsine/uniform expression from the collision proof. Set α=(1+λ)/2 and Y=αX. Define the four actual leading polynomials
`p_0(u)=−(λ+1)(3λ²+6λu+3λ−2u)/4`,
`p_1(u)=(7λ³+24λ²u+14λ²+24λu²+28λu+7λ+8u²+4u)/4`,
`p_2(u)=−(λ+2u+1)(−λ²+4λu−λ+4u²+2u)/4`,
`p_3(u)=−λ(λ+2u+1)^2/4`.
Then the limit, locally uniform with one X derivative on X>0 and λ≥0 compact sets, is
`h^(−3) G_s(X/h;1+h,1−λh) → (1/(π X)) ∫₀^∞ e^(−Xu) [∑_{j=0}^3 X^j p_j(u)]/[√u (u+α)^(3/2)]du.`

For the exact jet, substitute x=1−hu, z=1−hZ, k=1/2−hK into the corrected U_j. The first nonzero homogeneous h degree is exactly j+3 in each polynomial. On the actual pin path Z=1/(1+h)→1 and K=λ/[2(2−λh)]→λ/4, giving the displayed p_j. At the same time put v=1−hw in the angular integral. The two Jacobian powers h² exactly cancel the endpoint arcsine and inverse-three-halves tilt powers. The tilt denominator tends to (u+α)^(3/2) after extracting h^(3/2), and exp[−ξ(1−xv)] tends to e^(−X(u+w)). The w integral gives 1/X.

For rigorous domination, on x≥1/2 one has u+w−huw≥(u+w)/2 and (1−qx)/h≥c(1+u), uniformly in bounded λ; U_j/h^(j+3) are bounded by fixed polynomials in u by the exact finite expansion. An X derivative introduces only polynomial factors. The x<1/2 sector is exponentially small uniformly in X bounded away from zero, even with the integrable x^−1/2 endpoint and polynomial powers of h^−1. Dominated convergence gives the stated C¹ limit. In particular, a simple layer zero at fixed λ>0 implies an actual simple physical positive-phase root for all sufficiently small h, with hξ tending to that layer zero. No uniformity for X→0 or ∞ is implied.

## Exact Bessel form

Define K_ν(a)=∫₀^∞ exp(−a cosh v)cosh(νv)dv. The layer is e^(Y/2)/(πX) times E(Y,λ)=A(Y,λ)K_0(Y/2)+B(Y,λ)K_1(Y/2), where
`A=(1+λ)(1−3λ)/2+(7λ−1)Y/2+λ(2−λ)Y²/(1+λ)−2λY³/(1+λ)²`,
`B=(5λ−1)Y/2+λ²Y²/(1+λ)−2λY³/(1+λ)²`.
For verification, rescale u=αv. Its base inverse-square-root moment is I(Y)=e^(Y/2)K_0(Y/2); the first inverse-three-halves moment is −2Y I′(Y). Higher moments obey the elementary recurrence obtained by v/(1+v)=1−1/(1+v), yielding the two Bessel coefficients exactly. The standalone symbolic replay checks the homogeneous physical jet, all coefficient identities, and the critical crossing calculations below.

At λ=0, E=−[(Y−1)K_0+Y K_1]/2. It recovers the collision boundary root Y=X_*≈.19530362286. This simple positive-layer root continues for small positive λ. Writing its phase coefficient as X(λ)=2Y(λ)/(1+λ), exact differentiation at λ=0 gives
`X(λ)=2X_*+[8X_*²+10X_*]λ+O(λ²).`
Indeed at the Bessel zero, E_λ=(2Y+3)K_0/2 and E_Y=−K_0/(4Y), so Y′=2Y(2Y+3).

## Critical layer near λ=1/3

Exactly at λ=1/3 the layer expression factors as
`E=−Y[(9Y²−10Y−16)K_0(Y/2)+(9Y²−2Y−8)K_1(Y/2)]/24.`
There is exactly one simple positive Y root at this value. To prove this, write a=9Y²−10Y−16, d=9Y²−2Y−8, and r=K_1/K_0. Only ( (1+√73)/9, 2 ) can contain a root, by the direct polynomial signs and K_ν>0. At a crossing r=−a/d, its derivative identity r′=(r²−1)/2−r/Y yields
`(a+d r)′=[9Y⁴−60Y³+92Y²+256Y+128]/(Y d)>0`.
The numerator is positive on this interval because Y≤2 gives −60Y³+92Y²≥−28Y²≥−56Y. All crossings have the same strict direction; the endpoint signs force exactly one. The outer positive root continues analytically when λ is close to 1/3.

For small Y, uniformly in such λ,
`E=A_0(λ)[log(4/Y)−γ]+(5λ−1)+O(Y[1+|log Y|])`,
where A_0=(1+λ)(1−3λ)/2, and its Y derivative is −A_0/Y+O(1+|log Y|). These follow from the defining Bessel integrals or their elementary differential identities and the standard small-argument estimates already justified in the collision positive-escape proof. At and slightly below 1/3 the expression is strictly positive near Y=0, so there is no inner positive root. For ε=λ−1/3>0 sufficiently small, there is **exactly one additional simple inner positive layer root**. On 0<Y≤exp[−1/(6ε)], the derivative is strictly positive and the value increases from −∞ to a positive value. From that cutoff to a fixed sufficiently small Y it stays positive, since A_0=−2ε−(3/2)ε² and (5λ−1)=2/3+5ε. The remainder is uniformly harmless. Its exact leading position is
`Y_inner = 4 exp(−γ−9/4) exp[−1/(3ε)](1+o(1))`.
This follows by solving the displayed small-Y expression for the logarithm, using −(5λ−1)/A_0=1/(3ε)+9/4+O(ε); the remainder divided by A_0 tends to zero at the root. Uniform real signs at large Y follow from both leading cubic Bessel coefficients being negative when λ remains near 1/3. Compact continuity around the simple outer root and exclusion away from it finish the layer count: exactly one positive scaled root for λ slightly below or equal to 1/3, exactly two for λ slightly above.

The actual finite-h persistence is asserted for each fixed λ in these intervals and each simple positive layer root. It is **not** a proof that there are no additional actual phase zeros escaping the compact X scaling window. In particular the exponential inner formula is not uniform in a further joint ε(h)→0 limit, and no inference about negative-phase roots is made from it.

Exact symbolic replay: [homogeneous layer checker](verify_joint_small_ratio_positive_phase_bessel_layer.py). Antecedent for λ=0 comparison only: [collision root escape](COLLISION_POSITIVE_PHASE_BESSEL_ESCAPE.md).
