# Exact global first split integration by one conic angle

The globally star-reduced physical Q/8 wheel admits a uniform exact first integration along a single split coordinate (y here), with the two other split labels and outer rates held fixed. This is a different projection from the verified elliptic x−z transverse line. The whole y interval evaluates in a finite elementary form: rational values in two endpoint radicals plus at most one ordinary arctan difference. This holds for the **fully summed** physical source at any a,b>0 and 0<x,z<1, not just for one diagram label. It is a reusable exact first reduction toward the complete fibre sign, not an assertion about the remaining x,z integrals.

At fixed (a,b,x,z), write
    U=a x z+b(a x+z)y = u_1(y+eta),
    V=a(1−x)(1−z)+b[a(1−x)+(1−z)](1−y)=v_1(xi−y).
Here eta>0, xi>1, u_1,v_1>0. After the proven global cancellation of U and V in each of the 24 angular groups, each reduced conditional channel is P(y)/[(u_1 v_1)(y+eta)(xi−y)]^(11/2), where P is polynomial of degree ≤20. The two angular coefficient channels depend on a,b only and can be carried linearly. With zeta=√[(y+eta)/(xi−y)] the inverse is y=(xi zeta²−eta)/(1+zeta²), and the exact differential becomes
    [2/( (u_1 v_1)^(11/2) (xi+eta)^10 )] ·
    P((xi zeta²−eta)/(1+zeta²)) (1+zeta²)^9 zeta^(−10) d zeta.
This is an even rational function. Its only possible finite poles are zeta=0,+i,−i; evenness excludes a simple pole at zero, and the other simple residues are opposite so they yield just one ordinary atan. Rational partial fractions (including the polynomial part) give a single elementary antiderivative whose two endpoints are zeta_0=√(eta/xi), zeta_1=√[(1+eta)/(xi−1)]. The positive branch is fixed on the physical integration interval. atan(zeta_1)−atan(zeta_0) can equally be one atan of an algebraic argument. This explains why a coordinate-axis elimination remains elementary, while a centered two-split transversal with both quadratic stars can retain an elliptic class.

## Exact physical nonzero example

At a=b=1 and x=z=1/2 the endpoint radicals are zeta_0=1/√5,zeta_1=√5; set theta=atan(2/√5). After extracting the known common positive 1/(128√3), the exact complete y-line equals J_0+Phi(3) J_1 with
    J_0=−1751977811872384 √5/26604703125 + (1539342144/5005) theta,
    J_1= 214538282008576 √5/2956078125 − (1697447936/5005) theta.
Both reduced numerators have exact y degree 12 at this slice. The combined coefficient of theta is strictly negative by exact directed rational bounds, so the conditional primitive's ordinary logarithmic pole survives the signed physical source. The physical definite line in the F normalization lies strictly between −0.388 and −0.387. This sign and the exact angle coefficient are verified without fitting constants or relying on high-precision comparison. It is not a sign theorem for other y-lines.

The same-stem standalone rebuilds the D4/Q/8 graph source, divides out both star factors, checks the differentiated conic rational/angle primitives, and certifies the exact endpoint values and signs. All geometry is valid on the open transverse square; singular transverse boundary limits require the separate split cutoff analysis, rather than unproved continuation of this formula there.


An independent cold run of the [standalone source verifier](ht-contact-H2-wheel-global-coordinate-split-conic-master-2026-12-21-replay.py) completed every assertion.
