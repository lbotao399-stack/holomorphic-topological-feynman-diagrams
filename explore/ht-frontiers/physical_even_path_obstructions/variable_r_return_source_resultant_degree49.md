# At most 49 potential exceptional return-source references, all even counts

## Scope

Keep the identical strict signed single-return graph family, old active geometry, normalization and g0=1. The return-source reference ξ is allowed to vary over positive reals; for any one graph integral it is held fixed. The theorem concerns the actual moving-w physical kernel with x,y,z and all original path/return widths integrated over their complete positive axes. It says nothing about a fixed final all-axis w period, nor about changing the graph, g0, or the marked sector.

There is an explicitly defined **nonzero** rational polynomial R(ξ), of degree at most 49, such that for every positive ξ outside its roots, all positive integer pair counts r=m/2 have a nonzero compact class and the established moving-w non-Liouvillian obstruction. Up to 49 complex source references can therefore *potentially* admit common complex r roots. There are no claims that R has degree exactly 49, that any root is positive, or that any yields a positive integer r or a vanishing full physical amplitude. At any fixed ξ there are at most seven possibly missed integer counts. The original physical ξ=1000 has no exceptions.

## Why ξ changes the source, not the width graph or normalization

The fixed source specifies the numerical old return reference current ξ; the ordinary old cut-source entries and the fixed new leaf reference value 1/g0 remain the same. In particular the 1/ξ reference return value that can be used to encode that current in an incidence replay is not the actual integration width c. In the positive physical chart, the effective width b, fibre variable v, source-independent precision A_b, J=d/D, Q=a/D and h_i=C_i^T A_b^(-1) C_e are defined by actual integration widths and the old cycle matrix. After the return-width and new-width reduction only Λ=ξ+v remains in the source factors:
    ordinary old current y_i^cut+(1−bΛ)h_i,
    return current ΛQ+J.
All covariances and the common signed minor stack are independent of ξ. The D^5 cancellation is the proved signed polynomial identity in these same Λ entries, not an identity at only one chosen ξ. No extra ξ factor is extracted that could artificially make the physical kernel vanish or change the family. The common removable factors are the fixed graph convention and
    (-1)^r (2r−1)!! C_r = (-1)^r (2π)^r/(2r+1)
at g0=1, as well as the positive-for-r≥1 beta normalizer Q_r. These do not depend on ξ.

The Gram, original contour endpoints, old cubic, branches and compact basis are therefore unchanged. For each fixed positive ξ the absolute positive/upper-approach estimates simply use a possibly different finite bound on Λ; for ξ in a compact interval that bound can be chosen uniformly. The finite old-density interpolation and linear contour argument, including the same two unpowered final branch flips, apply at each fixed reference. The positive ξ range retains a genuine fixed physical source, not a source that changes with the integration coordinate.

## Joint degree, exact nonzero anchor and resultant degree

Write c_0(r,ξ),c_1(r,ξ) for the normalized compact coordinates in the fixed old elliptic basis dz/Y,z dz/Y at w=1. They are polynomials over Q: all covariance, source-box moment, beta, x/y residue and compact reduction formulas use the fixed rational data and the same removed algebraic overall branch scalar. The compact reduction is linear on the finite rational normal-form space, whose existence and old pole support are established without fixing Λ numerically.

A sector with 2l mixed old slots and Λ degree k has new-slot coefficient of degree at most l in r. The cube moment of (ξ+v)^k has **joint total degree at most k in (r,ξ)**: its ξ^(k−j) coefficient is the j-th cube moment of a sum of 2r independent unit uniforms, and this is polynomial in r of degree at most j by [t^j]((e^t−1)/t)^(2r). After the signed quotient, the retained b^n term still requires n≥l+k−1. Clearing Q_r in the beta formula contributes degree 6−n in r. Hence c_i has joint total degree at most l+k+6−n≤7. The coefficient of r^7 in each is consequently a constant independent of ξ. (The direct old deletion-Gaussian leading formula gives the same independence.)

At ξ=1000 the exact p=1000003 anchors have both leading coefficients nonzero: 466189 and 905840 respectively. The p-unit 63×63 compact-plus-primitive minor and p-unit r-Vandermonde prove that the rational coefficients of those specializations are p-integral. The [explicit Bézout witness](variable_r_bezout_p1000003.json) is a multiplication-only certificate that the two degree-seven polynomials have gcd one modulo p. Hence their degree-seven Sylvester determinant at ξ=1000 is a p-unit. In particular both characteristic-zero r degrees really are seven and
    R(ξ)=Res_r(c_0(r,ξ),c_1(r,ξ))
is a nonzero element of Q[ξ].

The Sylvester determinant has 14 columns indexed 0,…,13, and row shifts 0,…,6 for each polynomial. In any nonzero determinant product one entry is selected per column and per row; the sum of the selected r exponents is (0+…+13)−2(0+…+6)=49. The coefficient of r^i in a joint-degree-seven polynomial has ξ-degree at most 7−i. Thus every determinant product has ξ-degree at most 14×7−49=49, and so does R. With both leading r coefficients constant nonzero, a specialization has a common complex r root precisely when this specialized resultant vanishes. A common positive integer r is only one possible cause and must be checked separately. For every positive ξ outside R=0 there are no actual compact-class failures; for every ξ, a nonzero characteristic-zero leading coefficient ensures at most seven r can fail.

## Exact congruence-safe infinite physical references

For either validated field p=1000003 or p=1000033, any positive rational ξ with p-integral denominator and ξ≡1000 modulo p gives the identical compact pair modulo p for every integer r. To see this first fix r=1,…,8: the old-point evaluation and all used denominators are unchanged, and cube moments are polynomial in ξ with p-integral coefficients (order at most eight). Hence selected right sides and the compact coordinates are p-integral and congruent to the ξ=1000 rows. The p-unit old minor and r-Vandermonde then preserve this congruence for the whole degree-seven r polynomials. Since the normalized pair is coprime in each of the two pinned fields, both specializations give no integral r exception. Nothing divides by Q_r at arbitrary r residues. The congruence families are dense in the positive reals (choose sufficiently large positive denominator not divisible by p). The resultant result also yields a real open neighborhood of ξ=1000 with no exceptions, independently of arithmetic congruences.

Dependencies: [exact original-width Beta elimination](unrestricted_original_widths_exact_beta_elimination.md) and [signed D⁵ cancellation](unrestricted_signed_five_determinant_inverse_powers_cancel.md); [common physical contour and compact extraction](unrestricted_eight_widths_physical_moving_cutoff_obstruction.md); [all-r compact theorem](variable_r_compact_arithmetic_certificate_proof.md) and [independently replayed second-prime certificate](variable_r_second_prime_full_certificate.md).
## Complete physical source upgrade

The [reciprocal exact resultant certificate](variable_r_every_positive_return_source_every_even_count.md) proves no common complex source root at any integer count. In particular there are no exceptional positive *real* physical source references for this family at g0=1. The older ≤49 projection bound remains valid for complex count/source pairs and is not a list of physical exceptions.
