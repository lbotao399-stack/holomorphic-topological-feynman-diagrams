# Exact incomplete elliptic physical off-balance line of the wheel fibre

For the complete signed Q/8 wheel split kernel, set outer shape (a,b)=(1,2), and fix y=1/4, x+z=1/2 in its unit split cube. This is an actual allowed physical fibre line, not a selection of Schwinger terms. Its complete conditional integral over x (with x+z and y fixed) has an exact incomplete elliptic evaluation and a nonzero second-kind de Rham class. This does not assert a property of the final integral over the remaining physical shape variables.

Write x=(1+t)/4, z=(1−t)/4 with −1≤t≤1, q=t². The two stars are (5−q)/16 and (45−q)/16. Since the line is symmetric, retain exactly the even contraction numerator and integrate 0≤q≤1. Let Phi=Phi(5)=sqrt(5) atan(1/sqrt(5)). The common physical angular denominator is sqrt(5)·6^(7/2). The line measure after adding both halves of t is dq/(4 sqrt(q)). The exact answer in the split F normalization is

    [16^13/(4 sqrt(5) 6^(7/2))] [J_0 + Phi J_1],

where q is now the elliptic argument, Y²=q(q−5)(q−45), and

    J_i = 4 sqrt(11) h_i + A_i I_0 + B_i I_1,
    I_0 = ∫_0^1 dq/Y = (2/sqrt(45)) F_inc(arcsin(1/sqrt(5)) | 1/9),
    I_1 = ∫_0^1 q dq/Y = (90/sqrt(45)) [F_inc(arcsin(1/sqrt(5)) | 1/9)
                                          −E_inc(arcsin(1/sqrt(5)) | 1/9)].

Here F_inc and E_inc are Legendre's incomplete elliptic integrals, with the parameter (not the modulus) written after the bar. For the ordinary H density multiply by its known positive outer prefactor at (1,2). The exact coefficients are

| i | A_i | B_i | h_i |
|---|---|---|---|
|0|−611791041/7704277975826432|−105796459963/187604171489280000|348809268591315221/111670350505634043002880000|
|1|32506689123/385213898791321600|825081550221/1375763924254720000|−5886981766012911/1772545246121175285760000|

## Exact source and independent cohomology

Evaluate the signed row sum before radial reduction. The split factor is obtained from x,z and their complements (1±t)/4 and (3∓t)/4, the y factor 3^(5−n_y), and the physical rate dressing 2^(10−m_y−n_y). After multiplying the two positive star polynomials raised to powers M−4,N−4, a common denominator 4^32 accounts for both polynomial stars and split factors; its row compensation is 4^(k+l). Average t and −t by extracting the even powers and retain the exact two angular numerator channels at b=2. This yields numerator polynomials W_i(q). For D=q(q−5)(q−45), the replay reduces the differential
    W_i(q) dq/[Y (q−5)^6(q−45)^6]
by the identity d(R Y)=(D R'+D'R/2)dq/Y. At each branch pole q=r with r=5,45, the leading coefficient of the derivative for R=(q−r)^(−j) is D'(r)(1/2−j), which is nonzero. This removes poles successively. Polynomial degrees above one are removed by R=q^(j−2), whose leading factor is j−1/2. The final identity is differentiated back exactly. At q=0 the rational R has no pole and Y vanishes; at q=1 the boundary value is R(1)Y(1)=4sqrt(11) h_i. The replay also checks each exact special-function expression against direct high-precision quadrature, separately per angle channel.

The de Rham determinant is
    A_0 B_1 − B_0 A_1 = −2357796777268737303/66245423134826143232760479744000000 ≠ 0.
The two basis differentials dq/Y and q dq/Y are independent modulo exact differentials on this elliptic curve: any primitive of their combination would have no finite poles and could at most have a simple pole at the unique infinity; genus-one Riemann–Roch excludes that unless constant. Thus no scalar value of Phi can cancel the elliptic class. All differentials under discussion are of the second kind (branch local Laurent powers are even, so there are no residual simple poles). A residue-free differential with an elementary primitive would be exact: apply Liouville's theorem and trace to the base curve; any resulting logarithmic derivatives with cancelling residues combine to zero by grouping their constants over a Q-basis and using their integer divisors. This proves non-elementarity of the conditional radial primitive, not transcendence or independence of its definite endpoint value.

## Transfer to neighboring outer shapes and line labels

In conductance coordinates (a x,b y,z), the two stars are sums of pair products of that vector and its complementary vector (a,b,1) minus it. In a plane of fixed sum, their centers differ only along the projection of (a,b,1) to the zero-sum plane. Along any transversal line perpendicular to that projection, share a transverse coordinate t; both stars have the forms A−t² and B−t² after a common scale choice. The polynomial numerator splits into even and odd parts. The even primitive pushes to the elliptic q=t² curve above; the odd part pushes to the genus-zero curve y_c²=(A−q)(B−q). They are opposite eigenspaces of t↦−t on the original quartic cover, so the elementary odd sector cannot erase the nonzero even cohomology. The degree-two pullback of a nonzero elliptic class is nonzero (trace times pullback equals degree). The exact determinant and distinct branch values persist by continuity in an open neighborhood of the displayed shape and line. This is a concrete reusable physical elliptic family, not a universal obstruction for every off-balance line.


## Zariski-open generic transfer and varying elliptic modulus

The preceding transfer can be made rational without choosing unit vectors. Put d=(a,b,1), c=d−mean(d)(1,1,1), r=(b−1,1−a,a−b), and X_0=sigma(1,1,1)+tau c. Conductance coordinates run over X=X_0+t r. Both centers are perpendicular to r. The two quadratic constants are A=sum_(i<j)(X_0)_i(X_0)_j and B=sum_(i<j)(d−X_0)_i(d−X_0)_j; the common coefficient of t² is L=||r||²/2. Thus on the nondegenerate domain L A B (A−B)≠0 the elliptic curve is Y²=q(A−Lq)(B−Lq), rationally in the four shape parameters. The two real angular numerator channels are rational functions of (a,b,sigma,tau), conditional numerator packing is polynomial after common denominator clearing, and the displayed Hermite algorithm is rational in these same parameters (the only needed inverse leading factors are the branch derivatives and half-integer index constants). A nonzero determinant at the verified point (a,b,sigma,tau)=(1,2,1/3,1/4) therefore proves a nonempty Zariski-open set with generic surviving elliptic class, intersecting the real physical box interiors in an open set.

This family does not just reuse a single elliptic curve: in the a=1,b=2,tau=1/4 slice the parameter m=A/B has value 1/9 and derivative with respect to sigma equal to 128/135 at the verified point. Since the Legendre j derivative at 1/9 is nonzero, the elliptic modulus genuinely varies. This generic assertion is about the line-level elliptic class; further integrations may still simplify definite periods.

The independent exact line-sign check expands the two positive binomial factors (1−q/5)^(-13/2)(1−q/45)^(-13/2), integrates each polynomial moment exactly, and bounds each remaining tail by its directed coefficient ratio. The angular Phi(5) is the alternating rational series sum (-1)^j/(5^j(2j+1)). They rigorously enclose J_0+Phi J_1 strictly between −8·10^(-13) and −7·10^(-13), before the displayed positive normalization. This sign check is not inferred from the high-precision numerical comparison.

[Exact source and Hermite replay](ht-contact-H2-wheel-offbalance-physical-line-elliptic-master-2026-12-21-replay.py). See the [minimal scalar order in the varying-rate family](ht-contact-H2-wheel-physical-offbalance-line-exact-order-six-2026-12-21.md).
