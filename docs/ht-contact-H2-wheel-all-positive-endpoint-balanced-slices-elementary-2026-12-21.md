# Every positive endpoint-balanced wheel slice has an elementary primitive

For the same outer-spoke t-slice, denote T=C(t)x²+B(t)x+A(t) as before, and let U be the contracted tree polynomial. The positive parameters p,q,c,s are the two fused edge rates, opposite outer spoke and split-spoke total; short (1,4) remains pinned at 1. This statement is about the particular algebraic reduction with the physical signed semicircle branches.

## Complete positive endpoint-balanced locus and root placement

As previously replayed, the only positive endpoint-balance condition is

    p(c²+cs+2c+s)<s,
    q = p s(c+1)^2/[s−p(c²+cs+2c+s)].

Under it T(t,1)=k² T(t,0)=k² A(t), with constant k>0: the two endpoint linear polynomials have common root and positive leading coefficients. In fact k≠1. Equal endpoint polynomials require simultaneously pq=p−q and c(p−q)+pq+p−q=0; together they force p=q and pq=0, outside the positive locus.

The double root in x above the real zero t0 of U is

    w0 = p(cq+cs+qs+s)/[s(cp+pq+p+q)].

Its numerator is positive. Its denominator minus numerator is q(s−pc), strictly positive on the locus because c²+cs+2c+s>c. Hence 0<w0<1. The formula follows either by the explicit rational substitution T(w,f(w))=0 and the squared numerator of U(f), or direct symbolic substitution. At w0 the explicit denominator of U(f) is (p+sw0)[−cq−s(c+q+1)(1−w0)], nonzero, so the corresponding finite t0 and double-root equation are genuine. In particular T(t0,x) is not identically zero: its coefficient of t at w0 (the same denominator up to a nonzero constant factor) is nonzero, f is nonconstant, and T(t0,w) is proportional to f(w)−t0 at nearby w. It is therefore a nonzero quadratic proportional to (x−w0)^2. It follows that A(t0)≠0 and k=(1−w0)/w0, not the rational opposite-sign alternative. This placement is the key extra conclusion supplied by positivity; it is not a further condition on the positive locus.

## Whole Wick numerator descends to a rational conic differential

Let v_± be the signed semicircle radicals of the two x-poles as in the explicit example. On t>0 the square-root product is k A/C; using B=(k²−1)A−C gives

    (v_++v_-)² = (k−1)^2 A [(k+1)^2 A−C]/C².

The discriminant factors as [(k+1)^2A−C][(k−1)^2A−C]. At t0, C=A/w0²=(k+1)^2 A. Thus **the factor selected by the physical signed radical sum is always U up to nonzero scalar**, rather than the other discriminant factor. The two factors are distinct: if they shared a root then A and C would both vanish there, contradicting the nonzero double-root quadratic at t0. Nor can the selected factor be identically zero, since then the x discriminant vanishes identically, whereas T(t,x)>0 with strictly concave coefficient for positive t and has distinct exterior roots. Therefore its proportionality to U is exact on the full positive endpoint-balanced locus.

For conjugate residue coefficients c0±c1 sqrt(D), the odd part is rational times v_++v_-, using (v_++v_-)(v_+−v_-)=v_+²−v_-², a rational multiple of sqrt(D). This works before knowing any numerical coefficient of the actual Wick numerator. Multiplication by the physical sqrt(t/U) chart factor then makes the odd part rational times sqrt(tA), and the even part rational times sqrt(tU) (absorb U into the rational prefactor). Simultaneous rationalization is immediate: let a=sqrt(tA)/t and b=sqrt(tU)/t; as A=A1 t+A0 and U=U1 t+U0, they satisfy the conic U0 a²−A0 b²=U0 A1−A0 U1, and t=A0/(a²−A1). All four coefficients are positive tree weights; the RHS is nonzero since A and U have different roots. A real point is supplied by every t>0, so elementary parametrization by lines gives a rational differential. Consequently the entire fixed-shape primitive is elementary for **every positive shape on this endpoint-balanced locus**. The result applies to rational or real positive retained shape parameters, allowing their corresponding constant field in the primitive.

Replay ht-contact-H2-wheel-all-positive-endpoint-balanced-replay-2026-12-21.py cold-checks the resultant, double-root symbolic identities, and factor allocation formula. Beyond this positive locus no classification is asserted. The all-one retained rates with s=2 are an exact outside counterexample: the endpoint resultant is nonzero and the physical slice is provably non-elementary by the separate nontorsion-residue proof. Nothing here determines the multivariate wheel period, and endpoint balance is a sufficient condition, not proved necessary for elementary specializations.
