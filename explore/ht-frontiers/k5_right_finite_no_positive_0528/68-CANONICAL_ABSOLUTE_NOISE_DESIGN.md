# Asymptotically optimal three-cap design with homoscedastic absolute mass noise

Use the same phase-free retained mass ratio F but assume independent equal-variance absolute errors, rather than equal log-response errors. Therefore the limiting sensitivity determinant is multiplied by the product of the three universal retained fractions f(z_i). Up to source/design-independent factors the objective is
    W=f(z1) f(z2) f(z3) |det[1,d(z_i),m(z_i)]|,
where f(z)=∫_z^1 T²(1-T)^(3/2)dT. This changes the design substantially. As z3→1 the weighted row is O((1-z3)^(3/2)), so there is no upper-edge divergence. The objective extends continuously to the closed ordered simplex and vanishes at coincident levels and at the upper edge. In contrast, moving z1 down strictly increases both its f factor and the unweighted concave area with z2,z3 fixed. Thus the lowest sample always lies at the lower allowed cap boundary. On the strictly exclusive open interval, the edge is only a supremum, approached from above; with a mandated safety floor use that floor. At the exact lower lobe cutoff (z1=c1/c2) its own contribution is zero and its first shape differential vanishes by the 5/2 exponent, so the exact physical first-derivative inverse still applies there. The evaluation can be C² but nonanalytic across that edge; a noise/design safety margin may nevertheless be appropriate.

## Exact unique global maximizer at canonical cutoff ratio c1/c2=1/2

Take z1=1/2 and let u=1-z2, v=1-z3, 0<v<u<1/2. The weighted row equals w^(3/2)[w I_2(w),(1-w)^3,w I_3(w)], where w=1-z and I_j is the exact polynomial in the universal design note. Direct determinant factorization yields, up to a fixed positive factor,
    W=(uv)^(3/2)(u-v)(1-2u)(1-2v)Q(u,v),
    Q=71u²v²−170u²v+107u²−170uv²+404uv−250u+107v²−250v+151.
Q decreases in each coordinate on [0,1/2]^2: its derivative in u is increasing in u (Q_uu=2(71v²−170v+107)>0), and at u=1/2 it equals −99v²+234v−143<0 on that interval; apply exchange symmetry. Thus Q≥Q(1/2,1/2)=279/16. Absolute Hessian Q row sums are ≤618 because Q_uu,Q_vv∈[0,214] and Q_uv∈[0,404]. Consequently Hess log Q ≤ (9888/279) Id as a quadratic form, discarding its negative rank-one term. The log boundary factors (3/2)log u+log(1−2u) in each variable contribute diagonal negative magnitude 3/(2u²)+4/(1−2u)²≥320/9: put x=2u, use 4/x²+4/(1−x)²≥32, plus 2/x²≥32/9 when x≤3/4, and the other term alone ≥64 otherwise. The log(u−v) term has negative semidefinite Hessian. Combining gives Hess log W ≤ −(1/10)Id throughout the convex triangle. Thus one unique global interior maximizer exists (W is positive inside and zero on every boundary) and is the unique critical point.

At rational (u0,v0)=(.35457319651348,.15329652304267), exact gradient L1 norm <2e−10. Strong concavity then traps the true maximizer within Euclidean distance 2e−9 of (u0,v0). Hence the optimal absolute-noise sample fractions are the lower edge 1/2, followed by z2=.64542680348652 and z3=.84670347695733, each latter value with error less than 2e−9. This proves an asymptotic physical design for this canonical ratio, not a finite-s numerical radius or an optimal interior pair for every possible lower safety floor.

Standalone symbolic/rational checker (Python 3 + SymPy, independent replay passed):

Run `python 69-check-canonical-absolute-noise.py` with SymPy for the exact symbolic checks.
