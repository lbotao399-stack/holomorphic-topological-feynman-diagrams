# Nonzero residue: the normalized odd wheel slice is not an algebraic exact derivative

Same five-shape short-spoke slice and definitions as the summed-pole descent proof. Drop only the constant normalizations independent of t (including the fixed split-total Jacobian, fusion factor, fixed Gaussian normalization, and pi). The odd pole-radical differential is the 1-form

    omega_odd = sqrt(t/U) U^(-2) Y(t) dt,

where Y is the Cauchy radical sum computed from A_m B(m+5/2,7−m)/(T^(7−m) U^m), with A_m the actual raw adjugate Wick numerator. This 1-form is NOT exact on its elliptic curve or any finite algebraic cover of it.

## Local trace at the U branch

Parametrize an individual pole T(w,t)=0 by

    t=f(w)=(20w²−22w−5)/(2(−6w²+5w+4)),
    U(f(w))=−(8w−7)^2/[2(2w+1)(3w−4)].

At w0=7/8, f(w0)=−13/11, and the pole map to the t-line has local degree two. The two poles collide away from x=0,1, so sqrt(w(w−1)) is analytic and nonzero. On the sheet of the endpoint conic where the unnormalized sum Y is odd under exchange of the colliding poles, sqrt(t/U) is also odd; their product is unramified at this point of the elliptic component. Equivalently use the analytic local lift sqrt(f/U) around w0 (simple pole), so that the two terms of the odd differential downstairs are the trace of a **single** one-pole differential in w. The other sign convention changes a common overall sign only. For meromorphic differentials the residue of the trace at the base point is the sum of the residues over it. Here there is one such pole point w0, so it suffices to compute its residue. This trace rule follows directly by integrating along the two local lifts of a small loop (or by using t−t0=c(w−w0)^2 times a holomorphic unit).

## Exact local coefficient

For fixed t let D_w=T_x(w,t), b the quadratic coefficient, and write
sqrt((w+y)(w+y−1))/sqrt(w(w−1))=sum H_l(w)y^l. Let n=7−m. The individual pole's contribution divided by sqrt(w(w−1)) is its finite Taylor coefficient

    R_m(w,t) = [y^(n−1)] A_m(w+y,t) (D_w+b y)^(-n) sum_l H_l(w) y^l.

Use t=f(w) *after* the x derivatives in A_m; collapsing beforehand would change the result. The one-pole differential upstairs, up to the single contour sign, is

    sum_m B(m+5/2,7−m) R_m(w,f(w)) U(f(w))^(-m-2)
      * sqrt(w(w−1) f(w)/U(f(w))) f'(w) dw.

The exact rational jet replay ht-contact-H2-wheel-normalized-odd-component-residue-replay-2026-12-21.py recomputes the full exterior cofactor and the 205 nonzero terms of its trivariate raw Gaussian numerator. The seven local pole terms have worst pole order 17, so coefficients only through Taylor degree 16 enter the residue. It then uses truncated fractions in u=w−7/8; the analytic normalized radical squared is w(w−1)f(w)/(U(f(w))/u²), with constant 1001/65536. Exact result:

    Res_{w=7/8} omega_one-pole =
      ± (1257512033201539843050419/911103605480100027899904) * sqrt(1001)/256.

This is nonzero. The sign reflects branch/contour convention and is irrelevant to exactness. Thus the normalized odd component has a differential-of-third-kind obstruction; it cannot be an algebraic total derivative. Any finite cover pulls a residue back to the nonzero ramification multiple. This does not prove a nonzero definite integral on the positive t-domain, and does not distinguish an elliptic primitive from a possible logarithmic term or classify the full graph's period.
