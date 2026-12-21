# Both zero-source middle-threshold kinematic zeros retain a nonzero logarithmic germ

Pin family (a,b,c)=(1,b,b+2), b>1, middle threshold h0=b². Work with the same normalized β=0 limit, physical direct first-cut difference, and increasing-v convention as the lemniscatic pin-family note. For Y²=r(1−r²), I_j=∫₀¹r^j dr/Y. Put t=I1/I0. The closed zero-source R0 formula gives the sign of −A(b)−3t B(b), where
A=b⁴−8b³−28b²+8b+75, B=b⁴+2b³+10b²−22b−15.
This is equivalent to the earlier quartic in z=b−1 with exactly two simple roots b>1. The two fully exact brackets are
1.248854809541 < b_minus < 1.248854809542,
3.964559768880 < b_plus < 3.964559768881.

## Certified arcsine ratio and quartic signs

Write I_j=π sqrt(2/3) E_arc[r^j (1+w)^(-1/2)], w=(2r−1)/3, with E_arc[r^m]=binom(2m,m)/4^m. Expand the binomial to degree 96, then use coefficient absolute magnitude ≤1 and |w|≤1/3 to bound each normalized moment tail by (3/2)(1/3)^97. Division of strictly positive rational interval endpoints bounds t. The dependency-free h_middle_beta0_roots_signs.py computes these rational bounds and verifies the quartic signs −,+,+,− at the four rational endpoints. Descartes and the earlier sign argument then prove uniqueness within each bracket and completeness. No floating root finder or transcendental evaluator is used in the certificate.

## New exact R1 and its signs at both crossings

Reuse C_b=[(b−1)^(3/2) sqrt(b+1) sqrt(2)(2b)^(3/2)]^(-1). From the actual first h jet, exact Hermite reduction of its rational zero-source term (1+r)V0(r) modulo d(A1Y), with A1 rational and finite at the two integration endpoints, gives
R1/C_b= −[U I0 + 3V I1/(b+1)]/[4608 b² (b−1)²],
U=3b⁶+76b⁵+339b⁴+496b³−1419b²−4220b+4245,
V=3b⁷−7b⁶−341b⁵−591b⁴+1373b³+2007b²−1115b−849.
The replay h_middle_beta0_r1_general.py computes the physical rectangular jet first, solves the coefficient identity for A1 with denominator (1+r)² and numerator degree≤5, and verifies the exact rational identity in b,r. Since A1Y vanishes at both r=0 and r=1 for fixed b>1, the discarded exact part has zero real-interval period.

At either R0 root, gcd(A,B)=1 implies B≠0, and t=−A/(3B). Exact factorization gives
A V−(b+1)B U = −4b(b−1) J,
J=29b⁸+272b⁷+280b⁶−2896b⁵−6338b⁴+3872b³+13160b²+10560b+837.
The same dependency-free replay proves by rational Bernstein coefficients that J>0 throughout both root brackets, B<0 throughout the first and B>0 throughout the second. Therefore R1(b_minus)>0 and R1(b_plus)<0. Since R0 vanishes nowhere else, the actual middle-threshold CCW defect is a nonzero germ for every b>1 in this normalized zero-source family. At both crossings it has a simple zero at h=h0 rather than disappearing as a germ.

## Exact obstruction, and the limit of the interpretation

One concrete operator consequence now follows without any global rank count: there is no single nonzero rational-coefficient linear differential operator in h, independent of b, annihilating the corresponding actual direct first-cut germs on any infinite subset of these b values. If such an operator existed, at each h=b² the direct germ would have to have a singular point of that operator. Otherwise every continued local solution at an ordinary point would be single-valued by analytic uniqueness, contradicting the nonzero local CCW defect we just certified (even when its *value* at h=b² is zero). Distinct b>1 give distinct singular points, while a rational-coefficient operator has only finitely many finite non-ordinary points after removing common rational factors. The same conclusion applies to a common rational operator for a physical uncut family when its continuation differences give these actual first-cut branches, since application of the operator commutes with analytic continuation and subtraction. This is a moving-singularity obstruction; it is not a claim about arbitrary meromorphic coefficients with infinite discrete pole sets.

The corresponding positive results are strictly local: the β=0 whole family nonzero statement, and the already certified β=1 explicit pins and small kinematic-root bracket, do not prove that all other finite cuts are independent, that wild asymptotic sectors have any fixed dimension, that global cyclicity or the final uncut transfer obstruction persists, or that a common cut order is generically 17 or an uncut order generically 18. In particular a b-dependent operator with constant order bound (or an operator over Q(b,h) or C(b,h)) is fully compatible with these local conclusions. No extension from the one-parameter curve to an open region in unrestricted kinematics follows merely from these formulae. The result at β=0 refers to the normalized source limit, which may intrinsically eliminate exponential sectors; those cannot be recovered from local β=0 log information.
