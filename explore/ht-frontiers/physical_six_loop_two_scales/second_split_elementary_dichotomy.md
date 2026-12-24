# Second-split primitives: exact elementary criterion from one affine infinity residue

This sharpens the branch split genus-one upper bound. An elliptic endpoint curve and even surviving mixed logarithms after both first x integrals do not imply non-elementary remaining y primitives. At fixed outer triangle shapes, held third split and other-branch data (or its first split integrated at the matched fixture), the actual y primitive is elementary if and only if one scalar coefficient has zero residue at either of the two infinities of a genus-zero auxiliary cover, under the nondegenerate endpoint-log hypothesis. This is about a moving y endpoint, not the final definite graph period.

## Auxiliary genus-zero differential

At x endpoints e=0,A, keep \(Z^2=uv\), \(H_e^2=a_e b_e\), \(T_e=va_e/(Z H_e)\) as in the exact split reduction. Write
\[
 R_e=(1+iT_e)/(1-iT_e),\quad L=\log(R_A/R_0).
\]
Each split monomial is polynomial in the raw times times half-integer powers of the two affine-in-x star polynomials. Its x-infinity residue, equivalently the atan coefficient up to a nonzero constant, is \(\mathbb C(y)/Z\): direct Laurent expansion at x→∞ uses only \(u,v\) as denominators (apart from y-independent outer factors). In particular no K denominator enters this residue, even though K appears in the first primitive. Holding fixed other branches or integrating their x first with y held, the field of constants may enlarge but this form persists. Write the total log coefficient as \(f(y)\), so the y integrand has the form \(g(y)+f(y)L\), with algebraic \(g\) over the common finite curve cover; after other-branch x integration at fixed other parameters, that integration contributes only constants and algebraic functions of y to \(g\).

The differential \(f(y)dy\) on the rational curve \(Z^2=uv\) can have poles only above \(u=0,v=0,\infty\). In a local square-root parameter at the first two roots, \(dy/Z\) is even Laurent times the local differential, and every rational function of y is also even Laurent. Thus there is no residue at either finite root. At the two infinities (unramified), the residues are negatives of each other by the Z involution. This reduces exactness on the auxiliary genus-zero cover to a single affine infinity residue; a residue computed on any finite pullback is just multiplied by the ramification index.

## If the infinity residue vanishes, the apparent ellipticity collapses

If both infinities have zero residues, genus-zero partial fractions give \(f(y)dy=dG\) for a meromorphic function G on \(Z^2=uv\). Its constant can be chosen so G is odd under the Z involution. The first x rational primitive can likewise be chosen odd in T because its rational integrand in T is even. Multiplying this rational primitive by its algebraic prefactor (rational times \(1/Z\)) therefore cancels its Z involution; its endpoint value lies in \(\mathbb C(y,H_e)\). Since \(H_e^2=a_e b_e\) is quadratic, this is another genus-zero field. The remaining rational endpoint part is hence elementary when integrated in y. For the log part, integration by parts gives
\[
 \int f(y)\log R_e(y)dy=G\log R_e-\int G\,d\log R_e.
\]
Both Z and H flips individually invert \(R_e\), so \(d\log R_e\) is odd under both involutions. Thus \(G\,d\log R_e\) is even under Z and descends to the genus-zero H cover. This also integrates elementarily. Subtract the endpoint contributions without needing their compositum as a rational chart. The same descent applies if the other branch x integration has already been performed: its own endpoint values or logarithms are constants for this y variable, and the physical finite polynomial separation orders the two integrations legitimately.

## If the infinity residue is nonzero, no elementary y primitive

Assume the nondegenerate K-root logarithmic divisor already verified for the actual A/B fixtures: there is a place above a K root where \(dL\) has nonzero residue, whereas \(f(y)dy\) is holomorphic at that place. Work on a finite algebraic function field K containing both endpoint radicals; all complex constants are permitted. \(L\) is transcendental over K by its nontrivial logarithmic monodromy. Suppose \(g+fL\) has an elementary antiderivative over \(K(L)\). Liouville's elementary integration theorem and trace/norm from any finite algebraic extension would give
\[
 g+fL=Dv+\sum_i c_i\,D r_i/r_i,\qquad v,r_i\in K(L),
\]
with constant \(c_i\) and \(D=d/dy\). At formal \(L=\infty\) each logarithmic derivative has no positive powers (the derivation \(DL\in K\) lowers the L degree). The proper rational part of v also cannot contribute positive powers. If the polynomial part of v had degree d≥3, its leading coefficient would be constant; the coefficient of \(L^{d-1}\) then says a meromorphic derivative equals a nonzero constant times \(dL\), impossible because \(dL\) has a nonzero residue. Thus v has polynomial degree ≤2; its quadratic coefficient is constant, and comparison at degree one forces \(f(y)dy=da+\kappa\,dL\) with \(a\in K\), \(\kappa\) constant. At the K-root log divisor the left side has zero residue, forcing \(\kappa=0\). At an infinity where \(f(y)dy\) has nonzero residue, it therefore cannot equal \(da\). This contradiction establishes non-elementary moving-endpoint dependence. It is not a theorem that a fixed definite period is non-MPL or numerically elliptic.

When the infinity residue is nonzero, choose a rational coordinate t on the auxiliary Z sphere sending its two infinity points to 0 and ∞. Subtracting a nonzero multiple of dlog t from f(y)dy removes both residues and leaves an exact meromorphic differential; the remaining non-elementary term can thus be written as a constant times the difference of the two endpoint integrals of log R_e·dlog t. For each separate endpoint, t generates the field of y,Z and R_e recovers T_e, hence H_e. The two explicit letters therefore generate the proved genus-one endpoint field, and do not have a common genus-zero rationalization. This does not preclude a different alphabet or a nontrivial combination of pullbacks.
