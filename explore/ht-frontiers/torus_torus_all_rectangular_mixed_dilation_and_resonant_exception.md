# All rectangular mixed orbits: exact dilation including repeated labels

Let Q=diag(1,b), b>0, and consider the full four-vector rectangular orbit (±p,±n), p,n positive integers, at λ=√(p²+n²/b). Its first possible physical-minus-real-lateral-average shell contribution is π S_{p,n}(b)/(4√λ) times ρ^(5/2)e^(−2πλ/ρ). The leading ρ^(3/2) coefficient vanishes for every mixed orbit. The second prefactor is `S_{1,1}(p²b/n²)` for all positive integers p,n. The phase degeneracies must nevertheless be handled separately:

- **If p≠2n**, including p=n with its zero-label pair,
  S_{p,n}(b)=S_{1,1}(p²b/n²)=4(15+110z−61z²)/[27z(z+1)], z=p²b/n².
- **If p=2n**, the repeated opposite-label pair requires the corrected weighted Watson expression below. Its sum with the distinct-label pair gives the same dilation formula.

These are per-orbit contributions. If other integer orbits have identical λ, their coefficients must be added before assigning the full shell sign. The formulas do not apply to axial p=0 or n=0 (previous different power results), or to higher powers at a zero of the displayed coefficient.

## Distinct integer phases and rational dilation
For representatives (p,n),(-p,n) the labels are respectively (p+n,n),(n−p,n). Outside p=n and p=2n they are all nonzero and each pair has distinct absolute values. Use the exact generic endpoint formula with
D_j=∏(x_j−x_l), B_j=Σ |v_j−v_l|²/(x_j−x_l), C_j=Σ |v_j−v_l|⁴/(x_j−x_l)².
It is invariant as a **rational expression** under simultaneous scaling (p,n)→s(p,n) with s>0 at fixed b: orthonormal vectors and analytic multipliers are unchanged, λ scales s, D_j scales s², B_j scales s^−1, C_j scales s^−2, and all three Hessian/cross/variance terms keep degree zero. The m2 contribution is independent of λ. Thus reduce algebraically to p=1,n/p. The preceding 132-point exact polynomial certificate proved the rational identity for p=1 as an identity in the parameter, not only at integer values. It can therefore be evaluated at n/p, even though the *physical* endpoint derivation is applied only at the original integer labels. This yields the stated generic identity with no use of a noninteger phase cancellation.

## Zero-label exception p=n is removable in the coefficient formula
The positive pair has labels (2n,n) and the negative pair (0,n). For the latter choose active nonzero-longitudinal source and transverse source as in the prior horizontal simplex calculation. Common n enters only via K=2πn. The Hessian moments are K^−2, shift/variance moments K^−3, and the variance-square moment of the group with nonzero H₀ is K^−4 exactly. These degree assertions hold for arbitrary transverse α,β: in the exact horizontal shear table the single-active group may have lower moments in variance square but its multiplier H₀ is zero; the other group's three V-components table has only K^−4. Since ξρ=K times the fixed orthonormal-frame inverse longitudinal scale, the coefficient is unchanged from n=1. This proves the same dilation value S_{1,1}(b) for p=n despite the distinct-label denominator singularity. The first phase cancellation in the zero-label case was proved separately earlier.

## Corrected opposite-label case p=2n

The two pair contributions must be combined with the full weighted Watson correction. The distinct (3n,n) pair contributes `[(5/18)b+(428/27)b²−(904/27)b³]/[b²(4b+1)]`. On the repeated (−n,n) pair, the corrected weighted saddle contributions give `(-576b²+96b+60)/(216b(4b+1))`; the large apparent phase terms cancel once the first Watson multiplier is crossed with the first variance term. The sum simplifies exactly to `(15+440b−976b²)/(27b(4b+1)) = S_{1,1}(4b)`, with no surviving term proportional to π²n². The earlier non-dilating formula is withdrawn.

See the [correction register](torus_axis_and_zero_label_audit_notice.md).
