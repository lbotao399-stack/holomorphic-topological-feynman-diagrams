# Exact conditioning of fixed-geometric broad-width contrasts

Scope: the preceding r-width first-moment estimators, with r=2m+σ, m≥1 and σ∈{0,1}, fixed c>1, z_j=c^j z. Write a_k=ℓ_(D,k)−ℓ_(N,k)/2 and g_N=N(0), so a_1>0 and g_N/a_1=33/8. The reported noise factors describe this specified estimator and geometry, not minimax constants over general measurement placement.

## Exact limiting weights and sharp noise constant

The limiting contrast w_j is encoded by P(X)=Σ_(j=0)^(r−1) w_j X^j. Its conditions are P(1)=0, P′(1)=1/(a_1 log c), double zeros at c^h for 1≤h≤m−1, and a simple zero at c^m when σ=1. Thus
  P(X)=[(X−1)/(a_1 log c)] ∏_(h=1)^(m−1) [(X−c^h)/(1−c^h)]² × [(X−c^m)/(1−c^m)]^σ.
This follows directly from the conditioned complete pairs and last singleton in the finite design; the regular kernel constants add multiples of already annihilated columns and do not affect P. All roots are positive, so coefficient signs strictly alternate. In particular
  Σ|w_j| c^(−j)=|P(−1/c)|.
Consequently the leading absolute adversarial noise amplification for the original ratio measurements is
  C_noise(c) ε/z,   C_noise(c)=g_N |P(−1/c)|
   =(33/8) [(1+c^(−1))/log c] ∏_(h=1)^(m−1)[(c^h+c^(−1))/(c^h−1)]² ×[(c^m+c^(−1))/(c^m−1)]^σ.
It is a sharp leading coefficient, not merely an upper bound: choose the signs of the individual ratio errors to align with the limiting weights.

To check that the dependence of columns on the noisy qhat readings does not alter this coefficient, write the estimator in the rescaled and column-subtracted system as e_M^T C(qhat,z)^(−1)Y(qhat,z), with e_M selecting M_1. Its coefficient matrix and q-derivatives are uniformly bounded, and C^(−1) is bounded for fixed r,c. The fitted scaled coordinates are O(1+|log z|+ε/z). Differentiation shows the column-dependence term is O(1+|log z|+ε/z) per reading, which is o(1/z) as z,ε→0. The direct Y derivative is g_N/z_j, with row weight tending uniformly to w_j. Integrating these derivatives over the measurement-error box gives leading worst-case perturbation (C_noise+o(1)) ε/z, uniformly for compact nonnegative exterior probabilities. This considers perturbation from the noiseless estimator at the same z; bias is accounted separately below.

## Leading deterministic bias constants at fixed c

Without measurement errors, for even r=2m the leading unmatched log term yields
  Mhat−M = a_(m+1) P(c^m) M_(m+1) z^m log z + o(z^m|log z|).
For odd r=2m+1 the M_(m+1) column is canceled exactly. For its J partner apply B_(m+1)=(log z) A_(m+1)+z^m[c^(mj)(a_(m+1)(q_j) j log c+b_(m+1)(q_j))]_j. Since P(c^m)=0 and q_j→1/2, the leading result is
  Mhat−M = −a_(m+1)(log c)c^m P′(c^m) J_(m+1) z^m/log z + o(z^m/|log z|).
The successive Laplace remainder is smaller in both cases. The remainders here are uniform on the compact exterior probability class. The largest absolute profile factors are M_(m+1)=1 and |J_(m+1)|=1/[e(m+1)] over all such probabilities, attained respectively by a shell at u²=1 and one at u²=exp(−1/(m+1)); no fixed density cap is imposed.

The geometry factors above are explicit:
  even: P(c^m)= (c^m−1)/(a_1 log c) ∏_(h=1)^(m−1)[(c^m−c^h)/(c^h−1)]²;
  odd: −(log c)c^m P′(c^m)= c^m/a_1 ∏_(h=1)^(m−1)[(c^m−c^h)/(c^h−1)]².

## Tight and wide geometric spacing

For c=e^η with η↓0,
  C_noise(c) ~ (33/8) 2^(r−1) / [((m−1)!)² m^σ η^(r−1)].
The individual weights after multiplication by η^(r−1) tend to the coefficients of (−1)^σ(X−1)^(r−1)/[a_1((m−1)!)² m^σ]; this is the exact coalescing-width finite difference. The even and odd bias geometry factors instead tend to m/a_1 and 1/a_1, respectively, because the product of (m−h)/h is one. Here the order of limits is fixed geometry followed by broad width; there is no claim of joint uniformity as c→1 and z→0.

As c→∞, C_noise(c)~(33/8)/log c, but the even bias geometry grows as c^(m²)/(a_1 log c) and the odd as c^(m²)/a_1. In addition, keeping every sampled width broad requires z c^(r−1) small. This quantifies the opposing tradeoff: coalescing widths severely amplify adversarial noise, while excessive spacing amplifies the first omitted moment and moves the last reading out of the broad regime. For fixed geometry, balancing just these leading bias and noise terms gives a c-dependence proportional to C_noise(c)^(m/(m+1)) C_bias(c)^(1/(m+1)), with the known ε and logarithmic exponents; C_bias is the corresponding worst-case bias coefficient above. This continuous asymptotic surrogate diverges at both geometry extremes and has some finite interior minimum. The next section checks uniqueness of this leading surrogate's minimizer. Neither result claims finite-tolerance or minimax optimality.

## Unique minimizer of the leading geometry surrogate (not a finite-noise claim)

The bias products simplify exactly, since (c^m−c^h)/(c^h−1)=c^h(c^(m−h)−1)/(c^h−1) and the ratios telescope under the permutation h↔m−h. Thus the even bias geometry is exactly c^(m(m−1))(c^m−1)/(a_1 log c), and the odd is exactly c^(m²)/a_1. Moreover the leading surrogate has a unique minimizer in η=log c>0. To prove it, write the noise factors as 1+c^−1=2e^(−η/2)cosh(η/2) and (c^h+c^−1)/(c^h−1)=e^(−η/2) cosh((h+1)η/2)/sinh(hη/2). The logarithm of C_noise is strictly convex: −log η is strictly convex, log cosh is convex, and −log sinh is convex on the positive ray; the exponential prefactors contribute only linear terms. The log of the odd bias is linear, and the non-linear contribution of the even bias is log[(e^(mη)−1)/η], with second derivative 1/η²−m²/[4sinh²(mη/2)]>0. Therefore m log C_noise+log C_bias is strictly convex; together with the two endpoint divergences this proves one and only one leading-surrogate optimum. Its exact scalar characterization is m(∂_η log C_noise)+∂_η log C_bias=0, with ∂_η log C_bias=m(m−1)+m/(1−e^(−mη))−1/η for the even case and m² for the odd. This uniqueness is only for the asymptotic leading surrogate at fixed r.

