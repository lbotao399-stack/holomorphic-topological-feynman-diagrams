# Universal ordered cap design for the near-onset physical inverse

This generalizes the pinned triplet but not the asymptotic regime: fix any cutoffs 0<z1<z2<z3<1, fix a ratio c1/c2 below z1, and take a genuine near-critical two-active scalene family c2=s→0. For each experiment keep the physical sample caps a_i=s z_i fixed as parameters vary. The asymptotic log-response Jacobian in the previous note reduces to the three-function Chebyshev triple (1,d,m), multiplied by nonzero physical factors including the directed T K. Here f(z)=∫_z^1 T²(1-T)^(3/2)dT, d=-z f'/f, and m is the corresponding upper-tail conditional mean of T.

Put w=1-z. Write I_j(w)=Σ_{k=0}^j (-1)^k binomial(j,k) w^k/(5/2+k). Then d=(1-w)^3/(w I_2), m=I_3/I_2. Direct differentiation gives
    d_w = -945(1-w)^2 A(w) / [2w² P(w)²],
    m_w = -315(1-w)^2 B(w) / [11 P(w)²],
    (m_w/d_w)'_w = 4w C(w) P(w) / [33 A(w)²],
where P=35w²−90w+63, A=5w²−18w+21, B=35w²−110w+99, C=5w²−22w+33.
All four quadratic polynomials are positive and decreasing on [0,1], by endpoint derivative/value checks. Thus d increases strictly with z and m as a function of d is strictly concave, because its second d derivative equals ((m_w/d_w)'_w)/d_w<0. The determinant with rows (1,d_i,m_i) is strictly negative for every strict ordered triplet. This is a Chebyshev determinant, not an assertion of total positivity of all observables/minors or of global inverse at finite r.

Quantitative design margin (only the limiting design factor). For z in [a,b]⊂(0,1), w_min=1−b, an elementary bound is
    d_z ≥ L := 945 a²·8/(2·63²),
    −m_dd ≥ κ := [4·16·8·2·8²/(33·21²·945·21)] w_min³.
Use A∈[8,21], P∈[8,63], C≥16 and strict signs in the rational formulas. Then
    −det[1,d,m] ≥ (κ/2) (d2−d1)(d3−d1)(d3−d2)
                ≥ (κ L³/2)(z2−z1)(z3−z1)(z3−z2).
The first inequality follows by writing m(d)=g(d)−κd²/2 with g concave and comparing its secant slopes from d1. In particular a compact separated cap design has a rigorously nonzero uniform limiting margin. This is not an explicit physical s0: one would still need uniform bounds for the higher joint analytic shape/carrier jets in the determinant remainder.

Standalone exact standard-library polynomial check (independently replayed):

Run `python 65-check-ordered-scalar-design.py` for the exact arithmetic check.
