# Actual signed logarithmic coefficient at the first negative endpoint node

Let w_* = -4011009003/12040039010. For the actual fixed-source diagonal conditional scalar,
S(w,w)=A_*(w)+B_*(w) log[1/(w−w_*)]
in a real-sided punctured neighborhood and its local complex analytic continuation. Both A_* and B_* are analytic at w_*: there are no polar terms and no higher log powers. The original signed normalization satisfies
  −10^21 < B_*(w_*) < −10^20.
In particular the direct physical germ tends to minus infinity as w decreases to w_* from above. This is a local property of the actual analytic continuation, not a sign of total J(0).

## Signed determinant normalization

Use u=(1,T,w,w) as unnormalized projective coordinates, t_i=(Du)_i, p_i=u_i/t_i, q=Σ p_i, s_i=p_i/q, and write radial r=q(z−1), so the active x_i=1+(z−1)p_i. Let Ψ be the tree quadratic, L=k·u, Q=u·D u, and c0=4017022008. Define tilde A=(∏t_i)a(x), tilde D=(∏t_i)d(x), tilde B=tilde D/z, and N=(∏t_i)^6 U0(x)(z−1)^5, each polynomial in z with homogeneous denominator-cleared coefficients. The radial identities give tilde D(0)=0, tilde A(0)=c0 Ψ L² and tilde B(0)=c0 Ψ Q. For either tilde A or tilde B, define its degree-six padded binomial polynomial for power α by the truncation of A0^6(tilde A/A0)^α or B0^6(tilde B/B0)^α. Equivalently it is Σ_{j=0}^6 binom(α,j)A0^{6−j}(tilde A−A0)^j, truncated at z^6 (and analogously for B). The signed F6 is the coefficient z^6 of N times these two padded polynomials for α=−3/2 and −7.

In the physical signed residue, r^5 dr contributes q^6(z−1)^5 dz, sqrt(∏s_i) contributes sqrt(∏p_i)/q², and the angular Jacobian in these unnormalized projective ratios is τ/(q^4∏t_i). Thus the powers of q cancel. Clearing the t denominators inside the residue leaves ∏t_i times τ, i.e. ΨQ; the radical remaining from p is sqrt(∏u_i). Consequently
 S(w,w)= C w ∫_0^∞ sqrt(T) F6(T,w)/[Ψ^(39/2) L^15 Q^12] dT,
 C=−720·10^28·c0^(−41/2).
The diagonal branch sqrt(w²)=w is fixed from positive w. This signed normalization uses the original angular Jacobian and no reorientation of the physical ray.

## Joint vanishing and real-sided subtraction

Write x=w−w_*. At (T,x)=(0,0), both u_1=T (using zero-based coordinate index 1) and t_1=(Du)_1 vanish: 2t_1(0,w)=∂_T Q(0,w), whose w-linear factor vanishes exactly at w_*. Every monomial generating tilde A and tilde D uses one factor t_1+(z−1)u_1 or −(z−1)u_1, so every coefficient lies in the analytic ideal I=(T,x). The polynomial tilde B inherits this by shifting z-coefficients. Each monomial of N uses exactly six factors in this coordinate, so its coefficients lie in I^6. Every padded binomial numerator for A or B is homogeneous of degree six in its jet coefficients. This proves all F6 terms lie in I^18, an exact joint statement not extrapolated from the T order alone.

Near w_* choose s=−β(w), where β is the simple Ψ root approaching zero. Then s is a local analytic coordinate with s/x positive at zero, and Ψ=(T+s) g(T,s) with g(0,0)=b>0. L and Q are nonzero near this point. Absorb their inverse powers, g^(−39/2) and the physical prefactor Cw into H(T,s); the local integrand is sqrt(T) H(T,s)/(T+s)^(39/2), and H∈(T,s)^18.

Fix a small positive upper anchor r and split off the regular outer integral. For positive small s split the inner integral at λs with fixed λ>1. On [0,λs], substitution T=sy leaves s^(−18) H(sy,s), which is analytic in s since the order is at least 18, and the y-weight is fixed and integrable. On [λs,r] use the uniformly convergent Laurent expansion
  T^(−19) H(T,s) (1+s/T)^(−39/2),
with H=Σ h_j(s)T^j and binomial coefficients c_k. Its only T^(−1) terms are j=18+k; the log coefficient is Σ_{k≥0} c_k s^k h_{18+k}(s), analytic. Nonresonant upper-anchor terms are analytic for |s|<r. At the lower anchor nonresonant terms have s-power j−18 times h_j(s), with no negative power because h_j(s) has order at least max(18−j,0). Their double sums converge uniformly locally by a Cauchy bound on h_j and λ^(-k), away from the exactly separated zero denominators. Thus the remainder is analytic. Replacing log(1/s) with log(1/x) changes only an analytic term. At the apex the log coefficient is exactly [T^18]H(T,0).

## Exact replay and numerical-sized rational enclosure

The checker authenticates the affine JSON, U layers and circuit source. It reconstructs the seven z coefficients of N at w=w_* by exact integer interpolation at T=0,…,24, with independent T=25 holdout; the degree ≤24 follows from 24 active powers. It verifies the two determinant constant normalizations, the joint vanishing generators, and the exact T-order 18 (T^0,…,T^17 vanish and [T^18] has negative sign). The normalized rational R=[T^18]F6(T,w_*) has SHA256 1cbec7fccf748bb33ee7a0e43ba59337da42c1e73b83e2d58d51293a8a09ac75 when encoded as the canonical Python Fraction string. No private coefficient payload is printed, only its hash. The physical log coefficient is precisely
  B_*(w_*) = C w_* R / (b^(39/2) L(0,w_*)^15 Q(0,w_*)^12).
These factors other than C,w_*,R are positive. Exact rational comparison after squaring, together with the negative sign, gives the stated interval; no quadrature or floating sign test is used. The implementation temporarily computes the normalized series of unit denominator factors as an independent jet expression; these do not affect the T^18 coefficient because the numerator has order exactly 18 at the node.

Run with positional args AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS and authenticated layer STREAM on standard input. The source file is data-free. The immutable replay fixture is the one used for the [actual physical period](J0_ACTUAL_DIAGONAL_PHYSICAL_SCALAR_MINIMAL_ORDER_FIVE.md); no source extracts are redistributed. Independent cold replay matched the coefficient digest and the exact signed interval.

The signed checker is [`check-J0-first-node-signed-log.py`](check-J0-first-node-signed-log.py).
