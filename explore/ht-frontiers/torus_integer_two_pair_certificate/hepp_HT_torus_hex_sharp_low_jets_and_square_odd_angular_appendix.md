# Sharp hexagonal lower jets and odd angular prefactors on square and hex shells

This appendix sharpens the fixed-real-Gram primitive-source paired scalar theorem in explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_complete_hex_triple_arbitrary_real_covector_rank.md.

**Hexagonal shell:** every unequal-norm case survives at the geometric action by S3, with E-containing cases by S2 as before. At equal norms a nonzero even covector component survives by S3 as before. The purely odd component gives full zero exactly on the same source-line dihedral orbit, and has **first** relative jet S6 off that orbit. This appendix fixes the exact K^4 coefficient of S6 and proves the lower jets zero; it does not need to infer the values of lower marker coefficients of S6. The resulting first physical radius power in the off-orbit odd case is 13/2.

**Square equal-norm shell:** the pure-odd off-dihedral-orbit case has first jet S4, with full S4 equal to the stated K^2 term. On-orbit odd inputs retain the exact full symmetry null. These are fixed shapes, not moving-shape estimates.

## A. Unequal-norm hex D/D/D determinant

Use length-one hex reciprocal axes k=(1,0), l=(-1/2,sqrt(3)/2), m=k+l. Source projection columns along k,l are (n,p),(j,q). Set x=n-j, y=p-q, u=n+j, v=p+q and R=x^2+xy+y^2. All x,y,x+y are nonzero in D/D/D. Rotate the source and covector frames with their signed orientations (Replay A). In the k frame the source transverse entries are (p+n/2,q+j/2)/h, with h=sqrt(3)/2, and d=(D,hE). Clear the nonzero row denominators: for S2 multiply by 27(jp-nq)h^2 times the product of squared phase differences; for S3 multiply by 108h^4 times the product of fourth powers of phase differences. Starting from the exact signed distinct S2,S3 including m2, the two-row determinant is

$$
324 x^2 y^2(x+y)^2(vx-uy)^2R^2(2ux+uy+vx+2vy)H,
\quad H=2R^3-9x^2y^2(x+y)^2.
$$

Independence gives vx-uy != 0 and 2ux+uy+vx+2vy is a nonzero multiple of the source-norm difference. The exact identity

$$
4R^3-27x^2y^2(x+y)^2=(x-y)^2(2x+y)^2(x+2y)^2
$$

proves H >= (2/3)R^3 > 0. Thus rank is two for any real d. This removes the previous D/D/D cap 80 on unequal-norm hex shapes; the already published resonant cases cover the remaining labels by S2/S3.

## B. Equal-norm odd angular generators

In one frame write a+b=2(x,y), a-b=2u(-y,x), d=kappa(a-b). The common u is nonzero by independence; the replays set kappa=1 and linearity restores any real multiplier. On a shortest square or hex axis, same/opposite projections force exchange of source lines by a lattice-axis reflection. In the hex case a primitive zero projection means the source is a unit of the hex form, as is the other source at equal norm; hence they are in the same dihedral orbit. The analogous square unit argument holds. Thus the off-orbit odd cases at issue are fully distinct on each retained pair.

The exact top endpoint result, including simple m2, is

$$
[K^2]S_4^{\mathrm{square}}=\frac{30976}{243}\kappa uxy(u^2-1)(x^2-y^2),\qquad
[K^4]S_6^{\mathrm{hex}}=\frac{34976}{729}\kappa uxy(u^2-3)(3u^2-1)(x^2-3y^2)(3x^2-y^2).
$$

Replay B is a symbolic distinct translated-pole calculation: it clears a common rational denominator before coefficient arithmetic, then adds the two square or three hexagonal unoriented pairs. Its indexing is [z^j]T=[K^(j-2)]S_j.

The zero factors are exactly the lattice orbit conditions. Write the source-line angles as phi ± arctan(u), with phi the direction of a+b. A lattice reflection exchanges the lines iff phi lies on a lattice mirror: in square xy(x^2-y^2)=0, in hex xy(x^2-3y^2)(3x^2-y^2)=0. A lattice rotation exchanges the two independent lines iff u^2=1 in square or u^2=1/3,3 in hex. The full-contrast result in those cases is the known lattice/kernel symmetry, not a deduction merely from a vanishing top coefficient.

## C. First, not merely a cap

The already established per-mode odd identities are S2=416uxy/27 and S3=(15/8)S2, with S0,S1 zero in D. Both angular sums kill these terms. The full S4/S5 marker coefficients at kappa=1, from Replay C, are:

| jet | K^0 | K^2 |
| --- | --- | --- |
| 4 | 455uxy/36 | (32uxy/243)(369u^2 x^2-599u^2 y^2-599x^2+369y^2) |
| 5 | -455uxy/96 | (4uxy/81)(9589u^2 x^2-10739u^2 y^2-10739x^2+9589y^2) |

The square cancels S4's K^0 row, leaving the stated nonzero S4. In the hex sum all four polynomials cancel: they are odd separately in x,y and homogeneous of degree 2 or 4, so contain only angular harmonics of orders ±2,±4. Summing over 0, pi/3, 2pi/3 kills those. In the off-orbit hex case the S6 K^4 coefficient is nonzero. The length-one hex frame and integer sources are algebraic, and after dividing out the single arbitrary real multiplier kappa every coefficient of the Laurent polynomial is algebraic. Thus the nonzero marker coefficient implies physical S6 is nonzero at K=2pi by transcendence, regardless of the potential lower marker terms at S6. This proves the first jet is exactly S6.

Nonempty exact examples: square source columns (1,8),(4,7), d=a-b, have S4 K^2 coefficient 619520/27. Hex source columns (1,9),(5,6) both have hex form 91, have three D label pairs (1,5),(9,6),(10,11), and S6 K^4 coefficient 1566924800/81. Actual transfer uses the established fixed-Gram exact massless comparison and strict larger-action separation.

## Replays

A: exact two-row determinant and positive sextic, cold 3.77s wall, exit 0.
B: sparse rational top identities for square and hex, approximately 4.55s, exit 0.
C: [standalone lower angular replay](verify_hex_pure_odd_lower_jet_angular_terms.py), full S4/S5 plus exact angular specialization, 1m55.20s wall (59.34s CPU), exit 0. It reuses the public exact unique-D S5 generator and adds the sparse rational substitution; no appeal to a guessed highest angular degree is needed.

Public dependencies in the same directory as the older hex theorem: hepp_HT_torus_equal_norm_shell_covector_two_jet_criterion.md, hepp_HT_torus_distinct_node_top_phase_watson_generator.md, hepp_HT_torus_general_two_pair_criterion_and_bounded_exact_scan.md, hepp_HT_torus_unique_D_all_real_jet5_projection_and_jet24_closure.md. Exact physical mode comparison: explore/torus/modewise-massless-Laplace-and-massive-Poisson-test.md.

### Replay A

[Standalone cold replay](verify_hex_distinct_unequal_norm_low_jet_determinant.py).

### Replay B

[Standalone cold replay](verify_hex_square_pure_odd_top_angular_terms.py).
