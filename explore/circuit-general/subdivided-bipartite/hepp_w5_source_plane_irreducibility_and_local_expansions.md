# Cold proof: specialization, smooth cubic, and exact expansions

Normalize the physical amplitude by the common positive factor pi^3 and set X=pi^2. Write K=L+C with real coefficients evaluated at the physical X. Before evaluation, the cubic coefficients and the linear coefficients belong to Q[X]. Use C for the homogeneous degree-three form throughout this note.

## Irreducibility over Q(X), including denominator and degeneration issues

The exact cubic table clears denominators on multiplying by 718502400, giving a nonzero G in Z[X][s,t], homogeneous of degree three in (s,t). Apply the ring homomorphism Z[X] -> F5 which sends X to 1. The specialized binary form is
`4 s^3+3 s^2 t+4 s t^2+t^3`.
At (s,t)=(1,z) for z=0,...,4 its values are (4,2,4,1,4), and at (0,1) its value is 1, so it has no projective root in F5. Any nontrivial factorization of a homogeneous cubic over a field contains a homogeneous linear factor and hence a projective zero. Therefore this reduction is irreducible.

Suppose G factors nontrivially over Q(X) in the source variables. Because the product is homogeneous, both factors can be taken homogeneous: over a domain, the least and greatest source total degrees of a product are respectively the sums of the least and greatest degrees, so the vanishing of their difference forces both factors to have a single total degree. Clear the factor denominators and divide contents in the UFD Z[X]. The resulting factors A,B are primitive homogeneous positive-degree forms in Z[X][s,t]; Gauss's lemma makes AB primitive, so G=c(X) A B with c in Z[X]. Alternatively the last assertion follows prime-by-prime: a nontrivial denominator of c would have to divide every coefficient of AB, contradicting primitiveness. After reducing mod 5 and setting X=1, neither the content nor either factor can become zero because the specialized product is nonzero. Homogeneous source degree cannot drop without the entire form becoming zero: every surviving monomial has the same source degree. Thus the two positive-degree factors survive, contradicting the mod-5 irreducibility. This is irreducibility over Q(X), not irreducibility of the physical real binary form.

Write the physical linear form as L(s,t)=ell*s+m*t, where ell,m are the evaluated rational polynomials in X. The known positive diagonal linear coefficient proves the two polynomials are not both zero. The exact resultant expression C_X(-m(X),ell(X)) is nonzero in Q[X]; otherwise the nonzero direction [-m(X):ell(X)] defines a Q(X)-linear factor of C_X. Since pi^2 is transcendental, the resultant remains nonzero at physical X. This covers the parameters ell=0 and m=0 without dividing by either. No affine or projective factor associated with a common L/C ray can occur.

## Smoothness and real topology

Homogenize the affine amplitude to F(s,t,w)=C(s,t)+w^2 L(s,t). The verified discriminant of C at physical X is negative and nonzero, so C has exactly one real simple projective zero and all its complex projective roots are simple. At infinity w=0, a singular point would require both source partials of C to vanish, which would mean a multiple projective root. In the affine chart w=1, a singular point of F also satisfies dF/dw=2L=0, so F=0 implies C=0. The no-common-direction result excludes every nonzero affine point of this kind even over C, and the origin is smooth since its gradient is (ell,m). Thus the projective cubic is nonsingular (and in particular has no hidden factor component).

On a direction z in the real projective line, K(r*z)=r*(L(z)+r^2*C(z)). The condition for nonzero zeros is C(z)L(z)<0, with r^2=-L(z)/C(z). There are exactly two simple projective zeros of C*L, one of each kind, so their sign switches divide the projective circle into two arcs and precisely one is active. It has two affine lifts, which meet at their common L-null endpoint at the smooth origin, and extend to infinity at their C-null endpoint. This gives one smooth connected affine component with two ends, and a single real projective component after their common point at infinity is restored. The diagonal ray is definitely active because its established C is negative and its established L is positive.

## Exact local tangent series

Let e=(-m,ell) be a tangent vector and n=(ell,m)/(ell^2+m^2), so L(e)=0 and L(n)=1. Write the point as u*e+v*n. Set A=C(e), B=(D_n C)(e), E=(D_n^2 C)(e)/2 and G=C(n), giving
`K(u*e+v*n)=v + A u^3+B u^2 v+E u v^2+G v^3`.
The derivative with respect to v at the origin is 1, so the analytic implicit branch is unique, odd, and has
`v=-A u^3 + A B u^5 - (A B^2+A^2 E) u^7 + O(u^9)`.
In particular the tangent line is L=0, and the cubic bending coefficient is nonzero because A is the no-common-ray resultant. With unit Euclidean tangent displacement h=u*sqrt(ell^2+m^2), the absolute transverse distance from L=0 is
`(|A|/(ell^2+m^2)^2) |h|^3 + O(|h|^5)`.
There is no quadratic correction.

## Exact asymptotic series and approach rate

Let alpha be the unique real slope of C=0; current certified interval is (-0.378095,-0.378094). Since C(0,1) is nonzero it is legitimate to write the ends as (s,t)=(R,alpha*R+w(R)), R tending to plus or minus infinity. Put c(z)=C(1,z), lambda=L(1,alpha)=ell+m*alpha, a=c'(alpha), b=c''(alpha)/2, c3=c'''(alpha)/6. Then a and lambda are nonzero and
`K(R,alpha*R+w)=a R^2 w+b R w^2+c3 w^3+lambda R+m w`.
Equivalently, z=t/s solves c(z)+tau^2*(ell+m*z)=0 with tau=1/R. Analytic implicit solving at (z,tau)=(alpha,0) gives one branch analytic in tau^2. In particular
`w(R)=h/R+k/R^3+j/R^5+O(R^-7)`,
where `h=-lambda/a`, `k=-(b*h^2+m*h)/a`, and `j=-(2*b*h*k+c3*h^3+m*k)/a`.
The asymptote is the line t=alpha*s with zero intercept. The exact signed Euclidean distance to that line is w(R)/sqrt(1+alpha^2), and the absolute Euclidean distance is asymptotic to |h| divided by the point's Euclidean radius. Thus the ends approach at the sharp inverse-radius rate, not merely a qualitative direction limit. Their projective slope error is h/R^2+O(R^-4).

The leading coefficient C(0,1) is negative and c has one real simple root, so a=c'(alpha)<0 (the other quadratic factor is positive on the real line after extracting the negative leading coefficient). The sign of h is therefore the sign of lambda: the two projective ends approach the root from larger slopes if lambda>0 and from smaller slopes if lambda<0. The still-pending exact orthogonal linear coefficient determines this sign and the numeric tangent, but not nonvanishing of h, the forced rate, the number of components, or smoothness.

