# Actual post-x,y unrestricted physical z cut with a genus-two algebraic logarithm

This concerns the actual signed ten-loop graph with two attached paths, fixed source ξ0=1000,g0=1, all five new/old return widths integrated on their independently unrestricted [positive axes](unrestricted_original_widths_exact_beta_elimination.md), and both original old x,y axes also integrated on (0,∞). With w=1 held, the resulting physical analytic function of z has a specified local variation that is **algebraic plus a nonzero algebraic multiple of the logarithm of a genus-two algebraic letter**. This is stronger than the marked-coordinate observation in the [old-axis reduction](unrestricted_two_old_axes_exact_logs_dilogs.md): here the letter occurs in a definite signed integral's actual variation. It is still an ordinary algebraic logarithm, not a non-ordinary elliptic period, arithmetic independence result, or obstruction to the broad algebraic-dlog class.

## Exact physical cut from the complete y integration

Let a=a0(y,z)+a1(y,z)x be the old deletion determinant and d=d0(y,z)+d1(y,z)x the contraction cofactor; w=1. Let ℓ include the sqrt(1000) normalization of the x column, so a1 d0−a0 d1=ℓ². The prior exact x primitive is
```
F_x(y,z)=A(y,z)−ρ(y,z)log((√(a0d1)−iℓ)/(√(a0d1)+iℓ)).
```
Here A is algebraic, the residue ρ is that at U=iℓ/√d1 on U=√a, and both are obtained from the actual fully signed kernel, not selected terms. Near the following corner, A is meromorphic in y,z with any local pole lying on d0=0. Indeed rational partial fractions in U use poles only 0,±iℓ/√d1, all disjoint there; the old endpoint is U=√a0 and hits only one of the conjugate nonzero poles when d0=0. The square roots a0,d1 are local analytic units at this corner.

Define z_d=−28139211124026001/16101217189062006000 by d0(0,z_d)=0 and y_d(z)=−d0(0,z)/∂_y d0. It is a simple event. The exact geometry checker shows at z_d the zero of a0 in y is 2.805119…·10^−8, the zero of ℓ is 5.019368…·10^−5, a1 and d1 have negative y roots, and all five roots are distinct. More precisely δ0=10^−8 lies below the small a0 root, δ1=10^−6 lies strictly between a0 and ℓ roots, and the a0 root has room for radius 10^−9. Both y_a′(z_d) and y_d′(z_d) are negative real. At the corner a0<0,d1>0,ℓ>0, with positive d0_y. The physical upper continuation of √a0 is the positive-imaginary lift at this corner, and √d1 is positive. Thus the numerator of the logarithmic letter has a simple zero at d0=0, while the denominator is a unit; their product before dividing is precisely a1 d0. Hence the local x expression is A−ρ log d0 plus a holomorphic term. This identifies the actual branch, not a formal symbol.

To reach this sheet, continue z from positive real into the upper half-plane, with the original x,y positive and other widths already Beta-reduced. At fixed positive x,y, a and d are affine in z with positive slopes, and on compact upper approaches they are uniformly nonzero relative to their z=0 positive Gram estimates: write each as its z=0 value times 1+z k, with real k in a bounded nonnegative interval via the positive rank-one update (use the rank-one contraction form for d). Thus the actual positive germ continues to the chosen upper point without a hidden contour choice. Near z_d, the tail y≥δ1 is holomorphic across the small z disk: at z_d and y=δ1 the old deletion precision is positive definite (one rank-one negative z update has not reached its first determinant zero there); positive x,y updates preserve it and the compact z perturbation obeys the same Gram estimates. The between-piece y∈[δ0,δ1] has only the simple a0 root near the positive path, which lies below the real path on upper approach because y_a′<0. A fixed upper semicircle of radius 10^−9, after shrinking the z disk, is homologous to the original upper-germ y arc and excludes all contacts. In particular d0's root stays strictly below δ0 in modulus, and a1,d1,ℓ have no roots near this between-piece. Both parts are therefore invisible to the local z_d loop. This is why the earlier a0 threshold does not silently add a competing nonalgebraic term here.

On y∈[0,δ0], take one counterclockwise z loop about z_d. The moving y_d winds counterclockwise around 0. For A the variation is −2πi times its local y residue at y_d, an algebraic function. For the log term put Φ(y,z)=∫_0^y ρ(s,z)ds (analytic locally) and integrate by parts: ∫_0^δ0 ρ log(y−y_d)dy is an endpoint analytic at y_d=0 minus ∫_0^δ0 Φ(y,z)/(y−y_d) dy. Its variation is +2πi Φ(y_d,z). With the minus in F_x, the actual z variation of the complete x,y integrated kernel is
```
−2πi [ algebraic meromorphic residue from A + ∫_0^(y_d(z)) ρ(y,z)dy ].
```
One can read this equation initially as equality of upper-germ variations on a small punctured z disk, and continue afterwards to test functional algebraicity. It requires no complex interchange with the unrestricted old return b contour, already integrated by the exact positive Beta calculation.

## A nonzero log in the actual cut, and its field

The x residue in the fully signed kernel is rational times √d1(y,z). Use y variable V=√d1(y,z), with d1 affine. Its meromorphic differential ρ dy becomes an even rational form in V. The only potential finite poles arise at V=0 and at V=±V_ℓ(z) where ℓ(y_ℓ,z)=0; infinity and V=0 have zero residue by parity. No d0 pole remains in the residue coefficient: at x*=−d0/d1, the explicit x Taylor formula uses polynomial numerator, powers of d1 and a(x*)=−ℓ²/d1 only. Let τ(z) be the residue at V=V_ℓ. Thus
```
∫_0^(y_d) ρ dy = algebraic + τ(z) log W(z),
W=(V_d−V_ℓ)(V_0+V_ℓ)/[(V_d+V_ℓ)(V_0−V_ℓ)],
V_d=√d1(y_d,z), V_0=√d1(0,z).
```
This uses finite rational primitives on the V sphere; W→1 at z_d on the local branches, and the fixed branches give the cut's local logarithm. At z_d, y_d′≠0, d1_y>0, V_0,V_ℓ>0 with V_ℓ>V_0, so W is nonconstant (its first derivative through V_d−V_0 is nonzero). The exact signed finite-field replay shows τ is **not identically zero**, with normalized residues 520717 mod 1000003 and 477406 mod 1000033 at z=w=1. Since the branch locus is algebraic, the same actual coefficient remains nonzero as a germ near z_d. No algebraic residue from A or rational part can cancel the nonconstant log with nonzero algebraic coefficient; after finite base change the log has additive continuation around a divisor of W. This is a function-level assertion.

The two squared ratios s1²=V_ℓ²/V_0² and s2²=V_ℓ²/V_d² have each four simple odd-order branch places and share exactly three. Exact roots:
```
shared:
−1003201598399/804407604400600,
−1337671338669667/1340345007669667000,
−3017775261251/1007013758251000;
s1 only: −8051105079021001/4033095111046005000;
s2 only: −3224852441812601/808223425209601000.
```
There is no branch at infinity in either ratio. Exact geometry factors are in the replay. Therefore both square classes are independent, the biquadratic extension has degree four, and Riemann–Hurwitz with five branch places of inertia two gives genus two. W=(1−s2)(1+s1)/[(1+s2)(1−s1)] changes under each single sign flip (the respective ratio is a nonconstant square of one Möbius transform), and simultaneous sign flip sends W to 1/W. Nonconstant W therefore generates the full genus-two field, not just a rational subfield. No genus-zero parameter rationalizes W and z simultaneously; this follows directly from absence of a nonconstant map from a rational curve to its smooth projective genus-two curve. The proof does not rule out algebraic dlog letters, different representations, or evaluate the remaining complete z integral.

## Residue arithmetic and independent audit

Use ℓ₀=ℓ/√1000 as a rational polynomial, x*=−d0/d1, a*=−1000ℓ₀²/d1. For the common denominator exponent ν=29/2, write the actual cube-averaged b polynomial coefficients z_n(x,y), 0≤n≤11; they have x and y degree at most 12 separately by the marked/current slot bound. The x residue is the sum over n and Taylor index j≤n of:
```
β_n · [∂_x^j z_n(x*)/j!] · binom(n+1−ν,n−j)
   · a1^(n−j) · (a*)^(j+1−ν) · d1^(−n−1).
```
In the x Taylor coefficient, an x monomial p≥j contributes (−d0/d1)^(p−j). Multiplying the x residue by √a* d1^11 ℓ₀^26 clears all denominators in y, giving a polynomial P(y) of degree ≤35: each term has y degree at most 12+(p−j)+(n−j)+(23−n−p)+2j=35. Equivalently ρ=(i√1000)^−1 P(y) d1^(-21/2)ℓ₀^−27 on the chosen lift. Write ℓ₀=le(y−y_ℓ). Extract the degree26 Taylor coefficient of P(y)(1+(d1_y/d1(y_ℓ))(y−y_ℓ))^(-21/2), multiply by d1(y_ℓ)^−11 le^−27, yielding the stated normalized residue ((i√1000)/√d1(y_ℓ)) Res ρdy. All branch-scale factors are nonzero where used. Denominator units are checked modulo prime at exact sampled points; fixed integer interpolation and its good unit minors certify a characteristic-zero rational calculation, not a fitted special value. The prior x residue anchor is independently recovered in the checker.

## Replays

1. Exact geometry (Python+SymPy+htk.graph, `PYTHONPATH=code` from the repository root). It reconstructs original active precision determinants and exact corner root order/upper approach signs and both ratio branch sets. Expected EXIT0 and final certification text, <1s.

[Standalone replay](replay_unrestricted_post_xy_z_cut_geometry.py).

2. Complete signed finite-field replay, portable JavaScript. Run with Node as `node checker.js 1000003`; old incidence-derived integer C is explicitly given and earlier Python source checks pin its graph and sign. Expected P=1000003, anchor=511407, resY=520717, ys=165490, ds=925345 at p=1000003; anchor=926309, resY=477406, ys=149300, ds=160065 at p=1000033. Both exact replays passed. One lane runs a few minutes; algorithms evaluate two extra b nodes per x, one extra x node per y, and three extra y nodes. The output is an exact residue, not a floating-point quadrature.

[Standalone replay](replay_unrestricted_post_xy_z_cut_signed_residue.js).

The exact divisor argument in the [single-rational-cover logarithm corollary](unrestricted_z_cut_single_rational_cover_log_obstruction.md) excludes algebraic-linear combinations of rational letters on one common rational cover. It does not exclude algebraic dlog letters or resolve the full remaining definite integral.
