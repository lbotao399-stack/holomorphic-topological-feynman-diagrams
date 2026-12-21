# Ratio-only injectivity for compact signed exterior measures

Scope: the corrected rank-five Gaussian averaged response, with any real finite signed exterior measure μ on [0,A], μ≠0; in particular a smooth one-sign-change annular weight with zero total signed mass is allowed. Its complete ratio D_μ/N_μ is meromorphic on positive widths. Agreement of two such ratios on any positive open interval where defined implies that the signed measures are real scalar multiples. No positivity or fixed-sign assumption on the exterior is needed. The observable cannot distinguish a common nonzero rescaling, including sign.

## Exact strict sequence of logarithmic slopes

Let M_k(μ)=∫x^(2k)dμ. The earlier analytic/log representation remains valid, now with finite total variation: T_i^μ(z)=A_i^μ(z)+log z B_i^μ(z), z=L^(−2), where B_i^μ(z)=Σ_(k≥1) ℓ_(i,k) M_k(μ) z^k. At x=0 the Gaussian argument is zero and all positive-order log-moment terms have the continuous zero extension. The analytic blocks are holomorphic on a fixed disk, and the identity continues on the corresponding logarithmic surface. Exact density-tail coefficients gave ℓ_(i,k) proportional to a common alternating nonzero factor times the respective N_+,D_+ series coefficients at n=k−1.

Use the coefficient table in SIMPLE_RANK5_DENSITY_GLOBAL_MONOTONICITY.md. If P_N,P_D denote its common-beta/common-denominator plus polynomials, their difference ratio reduces exactly:
  P_N(n)=480(n+1)²[8n^4+32n³+20n²−24n+9],
  P_N(n)+P_D(n)=10800(n+1)².
Thus all ℓ_(N,k) are nonzero and the sequence
  ρ_k=ℓ_(D,k)/ℓ_(N,k)
     =−1+45/[2(8n^4+32n³+20n²−24n+9)], n=k−1,
is strictly decreasing, starting with ρ_1=3/2, ρ_2=−1/2 and tending to −1. The quartic grows strictly for real n≥1 since its derivative is 32n³+96n²+40n−24>0; its values at 0,1 are 9,45. In particular none of these ratios is 1/2, and no two distinct moment orders have the same slope.

## Signed normalization and uniqueness

The NN transform is not identically zero for any nonzero signed measure: otherwise its monodromy gives B_N=0, so all positive moments vanish. This implies support only at zero, by applying compact moment determinacy to the finite signed measure x²dμ, and then a nonzero atom at zero has nonzero constant NN response. Nontrivial positive-width poles or zero crossings thus do not obstruct agreement on an open subinterval where denominators are nonzero.

Cross-multiplying the two equal ratios gives H=T_D^μ T_N^ν−T_N^μ T_D^ν=0. The amplitudes are analytic on the right half-plane, so identity extends there. Continue H around a small circle on its log surface: it is a quadratic polynomial in log z with single-valued analytic coefficients, so its log-squared block vanishes:
  B_D^μ B_N^ν−B_N^μ B_D^ν=0.
Assume first both measures have some nonzero positive-order moment, of least orders k and l respectively. The coefficient at z^(k+l) in this identity is ℓ_(N,k)ℓ_(N,l)M_k(μ)M_l(ν)(ρ_k−ρ_l). Hence k=l by the strict sequence. Choose the real nonzero scalar c=M_k(μ)/M_k(ν) and set Δ=μ−cν. Its moments through k vanish except possibly M0. If a positive-order moment of Δ first survives at j>k, its own log-squared cross identity against ν gives coefficient proportional to ρ_j−ρ_k at z^(j+k), impossible. Thus all its positive-order moments vanish and Δ must be a multiple bδ₀. If supports avoid zero this already proves equality. In the general case, the remaining full cross-product is b[g_D T_N^ν−g_N T_D^ν], where g_D/g_N=1/2. Its log block has nonzero leading coefficient for ν with first moment k because ρ_k≠1/2, forcing b=0. If either measure has no positive-order moment, it is a multiple of δ₀ and its ratio is identically 1/2; the same nonzero gap forces the other measure to be supported at zero as well.

In particular no total-mass normalization is used. For a one-change annular profile oriented outer positive and inner negative, if M0=0, equality of masses and strict order in x make M1>0. In this case the broad ratio tends to ρ_1=3/2 because z log z terms dominate the regular z terms; in contrast M0≠0 gives broad limit 1/2. More generally within the one-change class, if M1=0 then equality of the x²-weighted positive and negative masses forces M2>0, so a positive-order anchoring moment is always available by order two. This describes the interior zero-mass case without incorrectly dividing by signed mass. When the sign orientation is fixed for nontrivial one-change profiles, the resulting scalar is positive.

## Optional algebraic recovery of the normalized moment block

This is an exact continuum statement, not stable reconstruction. At fixed z near zero consider the three lifted ratio values Q_j from log z+2πij, j=0,1,2, away from zeros of the relevant denominators. They lie on one Möbius function of j, and its value at infinity is U(z)=B_D(z)/B_N(z). If not constant, the formula is
  U=[2Q_0Q_2−Q_1(Q_0+Q_2)]/[Q_0+Q_2−2Q_1].
Indeed 1/(Q_j−U) is affine in j. Where the Möbius function is constant its value is already U (assuming B_N≠0). Isolated exceptional points are filled by analytic identity. Since U extends to z=0 with U(0)=ρ_k, this identifies the anchor order k, and one may set M_k=1. Coefficient matching in U B_N=B_D then recovers every successive positive moment, because its coefficient multiplying M_n is ℓ_(N,n)(ρ_n−ρ_k)≠0 for n>k. On an annulus these moments completely determine the normalized measure. If zero can carry an atom, reconstruct the nonzero-support part from its positive moments and extract the leftover normalized mass at zero from any regular width where Q≠1/2, via the full ratio. This algebra introduces no numerical stability claim.

Equivalently, the first nonzero term of the log-squared block can be read from the finite-order broad-width asymptotics without following individual continued ratios. The proof allows isolated real denominator zeros because it uses the cross-product on a regular interval, not a globally defined quotient.
