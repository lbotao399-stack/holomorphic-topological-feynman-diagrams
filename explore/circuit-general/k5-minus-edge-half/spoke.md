# Uniqueness subfamily for a fractional spoke

A single fractional index may also lie on a spoke of \(K_5-e\).
In the edge order and scalar normalization of [the main note](README.md),
write \(v\in\{0,1\}\) for that spoke's trivalent endpoint. Impose the
additional condition
\[
\sum_{e\ni v}\alpha_e=q.
\]
Then every convergent such period, at every positive strictly
half-integral \(q\), lies in \(\mathbb Q\pi^2+\mathbb Q\pi^4\).
At \(q=5/2\) this two-channel span is sharp: it occurs on 18
convergent labelled inputs (three per spoke). The other 354
convergent fractional-spoke inputs at this pole are not evaluated
by this argument.

Indeed the position powers \(\beta_e=q-\alpha_e\) of the mixed
star sum to \(2q\). In this special case the star–triangle change
of variables separates all three Schwinger integrals:
\[
J(\beta)=\prod_i\Gamma(q-\beta_i)a_i^{-2(q-\beta_i)}.
\]
This is the \(b=0\) case of the normalized position-star formula,
which does not require uniform fractional parity. The eliminated
star contributes one half-integral and two integral gamma factors,
hence a rational times \(\sqrt\pi\). The original three direct
edges contribute \(\pi^{3/2}\), and the non-eliminated star has
uniform half-integral position powers and contributes \(\pi\).
The angular integration contributes \(\pi^{-1}\). The shifted
direct powers are still integral or half-integral, so the
last triangle integral again has only rational and \(\zeta(2)\)
channels. Count the direct gamma factors *before* adding the
star–triangle exponents; the identity changes powers, not the
original direct-edge gamma normalization.

Take the fractional spoke to be \(02\) at \(q=5/2\).
The vectors
\[
(\tfrac12,1,1,1,1,2,2,2,2),\qquad
(\tfrac12,1,1,2,1,1,2,2,2)
\]
both give the unique star with position powers \((2,3/2,3/2)\).
Fix the terminal side 23 to unit length, and put \(u=|24|\),
\(v=|34|\), \(S=1+u+v\). The shifted direct powers in the
order \(23,24,34\) are \((3/2,3/2,1)\). The remaining stars
give \(2\pi/S\) and \(2\pi/(vS)\), respectively. After
removing \(2\pi^3\), the two integrands are
\(u^{-3}v^{-2}S^{-1}\) and \(u^{-3}v^{-3}S^{-1}\).
The perimeter-triangle prefactor is \(64\pi^2/3\) for both.

For the elementary evaluation, write \(J_{abc}\) for the integral
of \(P X^{-a}Y^{-b}Z^{-c}\) over the perimeter triangle in the
main note. The moments here are \(J_{213}\) and \(J_{222}\).
By multiplying each integrand by \((X+Y+Z)/2=1\) and using
permutation symmetry,
\[
J_{213}=\tfrac12(J_{113}+J_{203}+J_{221})
  =-\tfrac18+\tfrac{3}{16}\zeta(2),\qquad
J_{222}=\tfrac32J_{221}=\tfrac34-\tfrac38\zeta(2).
\]
Thus the two coefficient rows in \((\pi^2,\pi^4)\) are
\((-8/3,2/3)\) and \((16,-4/3)\), with determinant \(-64/9\).

Unlike the terminal-fractional lattice, this uniqueness condition
need not survive each cotree shift. No lower bound for the dimension
at every larger pole is inferred from this argument. This remains
only a subfamily of the mixed-star spoke sector.
