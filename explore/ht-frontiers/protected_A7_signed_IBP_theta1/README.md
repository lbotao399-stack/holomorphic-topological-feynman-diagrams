# Full signed four-axis IBP certificate at raw theta=1

This works on the [actual protected individual-width](../INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_130.md) fixed-source/fixed-other-width A7 ray for the protected held edge (6,7). It establishes A7(1)<0 by rational polynomial identities and integrability, not a numerical value, a derivative sign, or a sign at a different width. The explicitly positive-density interior witness at theta=1 means this addresses an actual cancellation that cannot be proved from pointwise negativity alone.

Let x=(x0,x1,x2,x3) be the positive integrated active widths, a and d the positive multiaffine affine-determinant polynomials, and U the signed reduced numerator, of degree at most six in each active variable. With all parameters fixed, the physical amplitude is −720·10^28 times the integral of U/(a^(3/2)d^7). Group U by powers in active variable x_j as U=Σ_{i=0}^6 x_j^i h_(j,i)(x excluding j). Define four integer polynomials

Q_j = Σ_{k=1}^7 Σ_{i=0}^6 C_(j,k,i) x_j^k h_(j,i).

The 196 integers C, flattened in j,k,i order with j=0..3, k=1..7, i=0..6, are in [the coefficient manifest](coefficients.json), SHA256 0f577af207182a0a626a6837e6a4bc712445ce35f2505f7f2bba7e8c05f4370d. Define

P=2·10^6 ad U + Σ_j[2ad ∂_j Q_j−3(∂_j a)dQ_j−14a(∂_j d)Q_j].

The independent cold replay of the [exact checker](check.py) verifies all 9^4=6561 active monomial coefficients of P at theta=1 are strictly positive. The aid of an LP was only to find C: the checker constructs all polynomials over the integers and does not invoke an optimization solver or numerical integration.

## Global boundary and exchange of integrals

Every Boolean active coefficient of a and d at theta=1 is positive, so a,d each exceed a fixed positive constant times Π_i(1+x_i), on the full nonnegative orthant. The same lower bound holds on every compact nonnegative theta interval since the affine slopes of the determinants are nonnegative. Independently of signs in their numerators, U/(a^(3/2)d^7) is absolutely bounded by a constant times Π_i(1+x_i)^(−5/2), because the active degree is at most six in every coordinate. Each Q_j is divisible by x_j, has degree at most seven in x_j, and degree at most six in each other coordinate. Its primitive Q_j/(a^(3/2)d^7) is zero at x_j=0 and tends to zero as x_j→∞ with uniform product majorant C(1+x_j)^(−3/2)Π_(i≠j)(1+x_i)^(−5/2). Its exact derivative has numerator 2ad ∂_j Q_j−3(∂_j a)dQ_j−14a(∂_j d)Q_j and denominator 2a^(5/2)d^8; degrees at most eight in each coordinate and thus product L1 majorant C Π_i(1+x_i)^(−5/2). These bounds justify Fubini and make each four-dimensional total derivative integrate to zero. Consequently the signed physical integral equals −720·10^28 times the integral of P/(2·10^6 a^(5/2)d^8), which is strictly negative.

Replay `python check.py AFFINE_JSON LAYER_MANIFEST_JSON coefficients.json < U_LAYER_STREAM`. Use the exact saved layer stream described in the [signed curvature certificate](../INDIVIDUAL_PROTECTED_WIDTH_PRACTICAL_RIGHT_TAIL.md). Canonical AFFINE_JSON SHA after canonical sort/separators is e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8. Generated raw U layers are not embedded in this package. No numerical LP solver is required for verification.

## What this resolves

For this held width, four exact total derivatives turn the signed integrand into a strictly sign-definite integral without evaluating its period. This is an integrated certificate, not a pointwise sign assertion on the original integrand. The neighboring interval proved below does not close the gap to the existing high-width sign interval.


## Certified closed held-width interval

The same integer weights define each Q_j using the active-coordinate coefficients of the full U(x, θ), so Q_j is now polynomial in θ. The boundary and integrability proofs continue to hold uniformly on the compact θ interval. The corrected P has held-width degree at most eight, since both determinants are affine in θ, U and all Q_j have held-width degree at most six, and the derivatives in P are active-width derivatives.

The [interval replay](check_interval.py) forms P exactly at nine integer held widths and recovers its shifted θ polynomial using exact integer finite differences. At each of the 6,561 active monomials it verifies that all nine degree-eight Bernstein coefficients in θ on **[49/50, 51/50]** are strictly positive. The expansion is exact and includes both endpoints. Thus the full physically signed A7 is strictly negative at every real held width in this interval, without numerical quadrature. The independent cold replay passed the fixed-width and interval guards on the same pinned inputs. This is not a broader interval or a derivative certificate.

Run `python check_interval.py AFFINE_JSON LAYER_MANIFEST_JSON coefficients.json < U_LAYER_STREAM` with the identical inputs used by the fixed-width checker.
