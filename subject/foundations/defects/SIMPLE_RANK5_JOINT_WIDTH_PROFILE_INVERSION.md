# Stable high-frequency log inversion from the exact rank-five width probe

Use the physically admissible two-label normalized rank-five average of SIMPLE_SOURCED_SINGLE_EAR_FINITE_WIDTH_SIGNED_PROJECTION.md, with exterior labels N,N,D, A>0, all nonshared old profiles constant, and shared marker f0=tent_δ. Let K(A,δ;g) be its signed normalized response and let ε be the fixed overall orientation sign. All statements assume the joint cutoff order and calibrated prefactor of that theorem. The exact response, after a scalar rescaling, is
$$
 \frac{126 A}{5}\,\epsilon K(A,\delta;g)
 =\int_0^\delta(1-x/\delta)[g(A)-g(x)]dx .
$$
No individual core label is assigned this known prefactor.

## Exact fixed-anchor width inversion and null space

Multiply the response on the left by δ, then differentiate twice in δ at fixed A. The result is exactly g(A)−g(δ) on 0<δ<A. This follows from two derivatives of the Volterra integral ∫_0^δ(δ−x)[g(A)−g(x)]dx; continuity of the admissible even g is sufficient. Thus the full fixed-anchor width scan determines g on [0,A] up to an additive constant, with arbitrary values beyond A invisible. Its null sector is precisely such locally constant profiles. This is an exact-data uniqueness statement, not a uniform noisy-data bound for second derivatives.

## Joint anchor-width inverse with an arbitrarily fixed ratio

Fix 0<ρ<1 and set δ=ρA for each A>0. Define the observed calibrated response
$$
 T_\rho g(A)=\frac{252}{5\rho}\epsilon K(A,\rho A;g)
            =g(A)-P_\rho g(A),\qquad
 P_\rho g(A)=2\int_0^1(1-s)g(\rho A s)ds .
$$
The full observation is injective modulo constants. There is a direct real-space inverse for bounded continuous admissible g:
$$
 \sum_{j=0}^{n-1} P_\rho^j T_\rho g(A)
 =g(A)-P_\rho^n g(A) \longrightarrow g(A)-g(0).
$$
Indeed each argument under P_ρ^n is at most ρ^n A, so continuity at zero gives the convergence uniformly on compact sets of A. This general series is telescoping, not asserted to converge absolutely without a modulus. If |g(x)−g(0)|≤C x^p for all small positive x, for fixed bounded A and sufficiently large n the error is bounded by C A^p [2ρ^p/((1+p)(2+p))]^n. This sharper rate follows by multiplying the independent single-step p-th moments (density 2(1−s) for s∈(0,1)).

## Exact log Fourier symbol and opposite stability from the rank-four broad probe

With H(t)=g(e^t), on a formal mode exp(iξt) the averaging symbol is
$$
 p_\rho(\xi)=\frac{2\rho^{i\xi}}{(1+i\xi)(2+i\xi)},\qquad m_\rho(\xi)=1-p_\rho(\xi).
$$
This is a bounded log convolution deriving from the beta density above; modal formula does not require inadmissible noncontinuous oscillatory profiles at x=0. Its modulus satisfies |p_ρ(ξ)|=2/sqrt((1+ξ²)(4+ξ²))<1 for ξ≠0. Thus the unique real zero of m is ξ=0, and it is simple, with expansion i(3/2−logρ)ξ+O_ρ(ξ²). At large |ξ|, m=1+O(ξ^(-2)): in contrast to the earlier rank-four broad kernel with (m\sim i/\xi), this rank-five measurement does not suppress high frequencies. For any band |ξ|≥e0>0 its inverse has multiplier absolute norm at most
$$
 \left[1-\frac{2}{\sqrt{(1+e_0^2)(4+e_0^2)}}\right]^{-1},
$$
uniform in ρ and in the high-frequency cutoff. This follows pointwise by the reverse triangle inequality or by a uniformly convergent Neumann sum. On general L² logarithmic test profiles the only conditioning obstruction is low frequency: for each fixed ρ, |m_ρ(ξ)| is comparable (with ρ-dependent positive constants) to |ξ|/(1+|ξ|), by the simple zero, no other zeros, and the large-|ξ| limit.

It is impossible to have one uniform inverse bound in log L² absent a low-frequency condition, even on smooth physical profiles vanishing near x=0 and at infinity. Fix nonzero φ∈C_c^∞(ℝ), take H_n(t)=n^(-1/2)φ(t/n), and define g_n(x)=H_n(log|x|) for x≠0, g_n(0)=0. These are bounded continuous even profiles, constant zero near zero and infinity on each n. Their log L² norms stay fixed. Translation estimate ||H_n(·-Y)−H_n||_2≤|Y| ||H_n'||_2, averaged over Y=−logρ−log s with expectation 3/2−logρ, gives ||T_ρH_n||_2≤(3/2−logρ)||φ'||_2/n. This is a genuine inverse-instability example with no additive-constant ambiguity in L². A similar rescaling without n^(-1/2) gives a sup-norm obstruction modulo constants.

## Check with admissible powers and independent exterior time integration

For any p>0 take g(x)=min(1,(|x|/A_*)^p) and A=A_*. It is admissible and calibrates the rank-five probe to the exact Tρg(A_*)=1−2ρ^p/[(1+p)(2+p)]. Independently, the opposite exterior time pair has normalized pointwise coefficient
$$
 \frac{2A}{\pi}\int_{t,s>0}
 \frac{e^{-(A-x)^2/t-(A+x)^2/s}}{\sqrt{st}(t+s)^2}\,dt\,ds
 =\frac{2A}{\pi}\int_0^1 \frac{\sqrt{q(1-q)}\,dq}{(A-x)^2(1-q)+(A+x)^2q}
 =\frac1{4A}
$$
for |x|<A. The first equality is total/split time followed by elementary total-time integration; the last follows from the rational substitution tan φ=sqrt(q/(1−q)) or direct beta evaluation. The factor 2 is its one original real time slot. Thus the width kernel does not rely on a separate approximation in x. The checker compares this original time-pair computation on several off-center x against its exact normalization and verifies the polynomial probe/multiplier calibration.


[Independent normalization and power-profile checks](check_simple_rank5_joint_width_profile_inversion.py).
