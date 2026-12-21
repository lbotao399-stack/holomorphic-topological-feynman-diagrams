# The eight-loop physical elliptic class has an independent held-time derivative

This computes a strictly new infinitesimal deformation, not just openness of the base nonzero residue. In the actual rank-one first-growth eight-loop graph, vary the held Schwinger time \(\tau=t_{89}\) at \(\tau=1\), leaving the four original free times \(x=t_{08},y=t_{12},z=t_{23},w=t_{56}\) as before. Then the fixed-source actual two-monodromy differential for the moving w-cutoff function has a Gauss–Manin derivative linearly independent of its base class. This does not claim anything about definite integration in \(\tau\) or the full graph period.

## Fixed current/source and actual analytic variation

Edge 89 is internal to the chosen cut side \(A=\{0,1,2,3,8,9\}\). Both its endpoints have the same physical potential, so varying its positive time leaves its zero deterministic current unchanged. All crossing times and vertex potentials are fixed; the source and the sole signed exterior term are therefore unchanged. In the scaled cycle matrix the variation is \(1000(\tau-1)C_{89}C_{89}^T\). There is no source differentiation, chart change, or change of list of exterior insertions.

In the verified four-time expression \(a,b,c,d,L\) and its numerator \(H\) now also depend on \(\tau\). For \(\tau\) near 1 the two local endpoint roots \(w_b(\tau)\) and \(w_*(\tau)\) stay simple and distinct and the same nonzero leading forms and contour separations persist. Choose enclosing local loops and connecting continuations at fixed contours, avoiding all other singularities in a small parameter neighborhood. The holomorphic source-fibre integrals and endpoint evaluation then differentiate under these continuations. Thus the same two actual monodromy differences, followed by differentiation in the moving w upper endpoint, give the family
\[
 \omega_\tau=R_\tau(w)\,dw/Y_\tau,\qquad Y_\tau^2=q_\tau(w)=g_\tau(w)L_{1,\tau}(w),\qquad R_\tau=f_\tau g_\tau
\]
up to a fixed nonzero convention constant. The underlying two monodromy jumps have no extra parameter-dependent contour pinches locally. Differentiating in \(\tau\) with projection \(w\) fixed gives
\[
 \nabla_\tau\omega_\tau\big|_{\tau=1}
 =\big(\dot R-R\,\dot q/(2q)\big)\,dw/Y .
\]
This is the Gauss–Manin representative, not simple differentiation of basis coordinates. For example choose cycles whose w-projections avoid the moving cubic roots and whose lifts vary continuously; their period derivatives are the integrals of exactly this differential. If a convention instead used a nonzero analytic normalization of the family, its derivative changes the new class by adding a scalar multiple of the original, which does not affect the independence test below.

## Degree bound, exact rank certificate

Both the base and derivative are odd meromorphic differentials, with poles only at the cubic branch points and infinity, hence second kind. The base \(R\) has denominator \(L_1^7 g^{10}\) and is \(O(w^{-1})\) by the prior residue bound. Differentiation of these rational factors and the extra \(\dot q/q\) increase each maximum finite pole order by at most one. At infinity the same \(O(w^{-1})\) bound persists, since the polynomial degree bounds and leading coefficients are locally uniform in \(\tau\). The new rational coefficient therefore has denominator dividing \(L_1^8g^{11}\). Its exact principal-part reduction uses
\[
 S=N/(L_1^8g^{11}),\quad \deg N\le29,\qquad
 R_\mathrm{der}=qS'+q'S/2+\dot A+\dot B\,w.
\]
To see existence, at each simple root subtract in descending order using the nonzero factor \(-m+1/2\) on the order-m principal part. This is Galois-compatible; sum the principal parts and choose \(S=O(w^{-1})\), so the remaining polynomial has degree at most 1. Uniqueness follows because an S with no poles and any nonzero polynomial part yields degree at least 2 after the same operator. Thus there are 32 canonical unknowns (30 numerator coefficients and the two derivative modes).

Rank-one dependence on \(\tau\) makes each vertex-cofactor/adjugate entry affine in the varied time. Compute its exact first jet by subtracting the value at \(\tau=1\) from the value at \(\tau=2\) before combining the four hafnian factors in a dual-number ring (do not finite-difference the full hafnian or the residue). The five determinant forms \(a,b,c,d,L\) are likewise affine in \(\tau\); for \(L\) use its adjugate-pairing formula. The exact residue series and normalized derivative are then evaluated in \(\mathbb F_p[\varepsilon]/(\varepsilon^2)\) at 38 integer w values. The full-rank linear reductions give:

| prime | base \((A,B)\), rank 29 | derivative \((\dot A,\dot B)\), rank 32 | determinant of the two rows |
|---|---|---|---|
| 1000003 | (841091,228911) | (892328,261440) | 89339 |
| 1000033 | (830726,681570) | (830488,927446) | 54073 |

Every divided quantity in those computations is inverted only at a field unit. For the rational canonical coefficient systems, full modular column rank gives a unit minor and forces their rational solutions to be p-integral; consequently the nonzero modular determinant certifies exact characteristic-zero independence. The two classes span the elliptic de Rham plane. Their interpretation does not depend on reconstructing large rational numerators.

By the established rational/algebraic dlog obstruction for finite covers, neither this external derivative of the moving-cutoff function nor any nonzero constant linear combination of it with the base function admits an algebraic function of finitely many algebraic-dlog words: the double monodromy derivative then gives the corresponding nonexact combination of independent second-kind classes; normalized trace cannot make it exact. Again this is an analytic statement about a parameter jet at a fixed external slice, not arithmetic of any later definite integral.

## Replay

Run with either prime as the sole argument, using the already pinned htk graph basis.

## Replay

With the repository's `code/` directory on `PYTHONPATH`, run `python held_time_gauss_manin.py 1000003` and `python held_time_gauss_manin.py 1000033` from this directory (requires SymPy).
